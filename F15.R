#!/usr/bin/env Rscript
# Nigeria GHS-Panel Wave 5 | F15 | Standalone SAP implementation | v0.4 | 2026-12-11
study <- "F15"
# Run from any directory. Each script includes all of its own derivation and validation code.
args <- commandArgs(trailingOnly = TRUE)
test <- identical(args, "--self-test")
if (!test && (length(args) < 3 || args[1] != "--run" || length(args) > 4)) {
  cat("Usage: Rscript study.R --self-test\n",
      "       Rscript study.R --run RELEASE_DIRECTORY NEW_OUTPUT_DIRECTORY [OPTIONAL_STUDY_INPUT]\n")
  quit(status = if (length(args) && !identical(args, "--help")) 2 else 0)
}
if (!requireNamespace("haven", quietly = TRUE)) stop("Install the haven package.")
stopifnot(length(args) != 4 || study %in% c("F07","F15"))
frame <- NULL
psus <- NULL
design_df <- NA_integer_
read_log <- list()
checks <- list()
linkage <- list()
estimates <- list()
record <- function(label, actual, expected = NA_real_) {
  checks[[length(checks)+1L]] <<- data.frame(check=label, observed=actual, audited=expected)
  if (!test && is.finite(expected) && actual != expected)
    stop(sprintf("%s: observed %s, expected %s for v03. Reconcile release or derivation.", label, actual, expected))
}
read_module <- function(name) {
  path <- file.path(input, paste0(name, ".sav"))
  if (!file.exists(path)) stop("Missing input: ", path)
  read_log[[name]] <<- data.frame(file=basename(path), md5=unname(tools::md5sum(path)))
  as.data.frame(haven::read_sav(path, user_na=FALSE))
}
save_table <- function(x, name) write.csv(x, file.path(stage, paste0(name,".csv")), row.names=FALSE, na="")
keys <- function(x, cols) {
  stopifnot(all(cols %in% names(x)), !anyNA(x[cols]))
  do.call(paste, c(unname(as.list(x[cols])), sep="/"))
}
join <- function(x, y, cols, add, label) {
  stopifnot(all(add %in% names(y)), !any(add %in% names(x)))
  left <- keys(x,cols); right <- keys(y,cols)
  if (anyDuplicated(right)) stop(label, ": duplicated source key")
  i <- match(left,right)
  linkage[[length(linkage)+1L]] <<- data.frame(join=label, rows=nrow(x), matched=sum(!is.na(i)), unmatched=sum(is.na(i)))
  for (v in add) x[[v]] <- y[[v]][i]
  x
}
person_key <- c("hhid","indiv")
roster <- function(visit) {
  x <- read_module(paste0("sect1_",visit,"w5"))
  stopifnot(!anyDuplicated(keys(x,person_key)))
  current <- x$NEWMEMBER %in% 1 | (x$NEWMEMBER %in% 0 & x$s1q4 %in% 1)
  ambiguous <- !(x$NEWMEMBER %in% 0:1) | (x$NEWMEMBER %in% 0 & !(x$s1q4 %in% 1:2))
  record("Roster records with unresolved membership",sum(ambiguous))
  x[current,,drop=FALSE]
}
binary <- function(x) ifelse(x %in% 1,1,ifelse(x %in% 2,0,NA_real_))
nonneg <- function(x) is.finite(x) & x >= 0
init_frame <- function() {
  cv <- read_module("secta_plantingw5")
  stopifnot(!anyDuplicated(keys(cv,"hhid")))
  f <- cv[is.finite(cv$wt_cross_wave5) & cv$wt_cross_wave5>0,,drop=FALSE]
  f$ps <- keys(f,c("strata","cluster"))
  psus <<- unique(f[c("ps","strata")])
  counts <- table(psus$strata)
  stopifnot(all(counts >= 2))
  design_df <<- nrow(psus) - length(counts)
  record("Positive-weight households",nrow(f),4715)
  record("Original planting PSUs",nrow(psus),511)
  record("Full-design degrees of freedom",design_df,505)
  frame <<- f
}
design_fields <- function(x) {
  i <- match(x$hhid,frame$hhid)
  x$w <- frame$wt_cross_wave5[i]
  x$ps <- frame$ps[i]
  x
}

# First-stage Taylor linearisation of weighted domain means. Every original PSU
# receives an influence total, including zero for absent/out-of-domain records.
# Adding influence vectors before computing variance retains paired covariance.
ratio <- function(d, value, domain=TRUE) {
  ok <- rep_len(domain,nrow(d)) %in% TRUE & is.finite(value) & is.finite(d$w)
  stopifnot(length(value)==nrow(d))
  x <- as.numeric(value[ok]); w <- d$w[ok]; p <- d$ps[ok]
  u <- rep(0,nrow(psus)); m <- NA_real_
  if (length(w)) {
    m <- weighted.mean(x,w)
    a <- rowsum(w*(x-m)/sum(w),p,reorder=FALSE)
    u[match(rownames(a),psus$ps)] <- a[,1]
  }
  list(m=m,u=u,rows=which(ok), ps=unique(p), event=unique(p[x!=0]), other=unique(p[x==0]),
       cases=sum(x!=0),hh=unique(d$hhid[ok]))
}
linear_se <- function(u) {
  by_stratum <- split(u, psus$strata)
  sqrt(sum(vapply(by_stratum,function(v) length(v)*var(v),numeric(1))))
}
# For quantitative means, strictly positive observations in two distinct
# PSUs support reporting. A zero observation is not required for amounts.
mean_supported <- function(r) length(r$event)>=2
report <- function(label,r,unit="mean",multiplier=1,ref=NULL,binary_terms=FALSE,flow=FALSE) {
  m <- r$m; u <- r$u
  binary <- unit=="percent" || binary_terms
  supported <- function(z) mean_supported(z) && (!binary || length(z$other)>=2)
  suppressed <- !supported(r)
  boundary_flow <- flow && length(r$rows)>0 && r$m %in% c(0,1)
  if(boundary_flow) suppressed <- FALSE
  allrows <- r$rows; allps <- r$ps; allhh <- r$hh
  if (!is.null(ref)) {
    m <- m-ref$m; u <- u-ref$u
    suppressed <- suppressed || !supported(ref)
    allrows <- union(allrows,ref$rows); allps <- union(allps,ref$ps); allhh <- union(allhh,ref$hh)
  }
  se <- linear_se(u)
  crit <- qt(.975,design_df)
  ci <- c(NA_real_,NA_real_)
  if (is.finite(m) && !suppressed && length(allps)>=2) {
    if (unit=="percent") {
      if (m>0 && m<1) ci <- plogis(qlogis(m)+c(-1,1)*crit*se/(m*(1-m)))
    } else ci <- m+c(-1,1)*crit*se
  }
  estimates[[length(estimates)+1L]] <<- data.frame(measure=label,unit=unit,n=length(allrows),
    households=length(allhh),PSUs=length(allps),nonzero_n=r$cases,nonzero_PSUs=length(r$event),
    zero_PSUs=length(r$other),reference_n=if(is.null(ref)) NA_integer_ else length(ref$rows),
    reference_nonzero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$event),
    reference_zero_PSUs=if(is.null(ref)) NA_integer_ else length(ref$other),
    estimate=if(suppressed) NA_real_ else m*multiplier,lower95=ci[1]*multiplier,upper95=ci[2]*multiplier,
    status=if (!is.finite(m)) "empty domain" else if(suppressed) "sparse; internal counts only" else if(boundary_flow) "observed coverage boundary; interval unavailable" else if(anyNA(ci)) "precision unavailable" else "estimated")
  invisible(r)
}
average <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain))
prop <- function(label,d,x,domain=TRUE) report(label,ratio(d,x,domain),"percent",100)
same <- function(a,b) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-9)))
# Optional synthetic cross-check of variance against a separately implemented
# stratified svymean, including PSUs with zero domain contribution.
check_engine <- function() {
  if (!requireNamespace("survey",quietly=TRUE)) stop("Self-test requires the survey package.")
  g <- design_fields(frame); g$v <- seq_len(nrow(g)) %% 5; g$in_domain <- seq_len(nrow(g)) %% 4 != 0 & g$ps != psus$ps[1]
  z <- ratio(g,g$v,g$in_domain)
  des <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  independent <- survey::svymean(~v,subset(des,in_domain))
  same(z$m,coef(independent)); same(linear_se(z$u),survey::SE(independent))
  g$den1 <- as.integer(g$in_domain); g$den2 <- as.integer(g$sector==1)
  g$num1 <- g$v*g$den1; g$num2 <- g$v*g$den2
  gdes <- survey::svydesign(~cluster,strata=~strata,weights=~w,nest=TRUE,data=g)
  totals <- survey::svytotal(~num1+den1+num2+den2,gdes)
  ref <- survey::svycontrast(totals,quote(num1/den1-num2/den2))
  z2 <- ratio(g,g$v,g$den2==1)
  same(z$m-z2$m,coef(ref)); same(linear_se(z$u-z2$u),survey::SE(ref))
  # Exercise the actual reporter, then discard fixture-only report rows.
  prior <- estimates
  on.exit(estimates <<- prior,add=TRUE)
  h <- g[!duplicated(g$ps),]
  amount <- as.numeric(seq_len(nrow(h))==1L)*5
  limited <- average("test sparse amount",h,amount)
  last <- function() tail(estimates,1)[[1]]
  stopifnot(is.na(last()$estimate),is.na(last()$lower95),last()$nonzero_PSUs==1)
  ample <- average("test positive-only amount",h,seq_len(nrow(h)))
  stopifnot(is.finite(last()$estimate),is.finite(last()$upper95),last()$zero_PSUs==0)
  report("test reference arm",ample,ref=limited)
  stopifnot(is.na(last()$estimate))
  prop("test substantive proportion",h,rep(TRUE,nrow(h)))
  stopifnot(is.na(last()$estimate))
  report("test perfect coverage",ratio(h,rep(TRUE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==100,is.na(last()$upper95))
  report("test zero coverage",ratio(h,rep(FALSE,nrow(h))),"percent",100,flow=TRUE)
  stopifnot(last()$estimate==0,is.na(last()$lower95))

}

analyse <- function() {
  r <- roster("harvest"); diary <- read_module("sect3c_harvestw5"); cv <- read_module("secta_harvestw5")
  diary$diary_link <- TRUE
  vars <- c("diary_link","s3cq1a","s3cq1b",unlist(lapply(c("s3cq2a_","s3cq3a_","s3cq3b_"),paste0,1:24)))
  d <- design_fields(join(r,diary,person_key,vars,"harvest roster to diary"))
  cv$harvest_sector <- cv$sector; cv$harvest_zone <- cv$zone
  d <- join(d,cv,"hhid",c("harvest_sector","harvest_zone","InterviewStart"),"roster to harvest timing and geography")
  matrix_of <- function(prefix) as.matrix(d[paste0(prefix,1:24)])
  x <- matrix_of("s3cq2a_"); gate <- matrix_of("s3cq3a_"); z <- matrix_of("s3cq3b_")
  inside <- function(m,values) matrix(m %in% values,nrow(m),ncol(m))
  sleep <- inside(x,1)
  valid <- inside(x,c(1:11,96)) & (
    (sleep & (is.na(gate) | inside(gate,2)) & is.na(z)) |
    (!sleep & inside(gate,2) & is.na(z)) |
    (!sleep & inside(gate,1) & inside(z,c(2:11,96))))
  age <- nonneg(d$s1q6) & d$s1q6>=15
  self <- d$s3cq1a %in% 1 & d$s3cq1b %in% 1
  sex <- d$s1q2 %in% 1:2; fem <- d$s1q2 %in% 2; male <- d$s1q2 %in% 1
  valid_day <- rowSums(valid)==24
  eligible <- age & self & sex & valid_day
  recode <- function(codes) {
    prim <- inside(x,codes); secondary <- inside(gate,1) & inside(z,codes)
    only <- valid & !prim & secondary
    list(P=rowSums(prim & valid),U=rowSums(valid & (prim|secondary)),D=rowSums(only),only=only)
  }
  care <- recode(c(5,6)); broad <- recode(c(4,5,6))
  stopifnot(all(care$P<=care$U & care$U<=24),all(care$D==care$U-care$P))
  record("Age-eligible roster",sum(age),15374)
  record("Complete design-supported diaries",sum(eligible & is.finite(d$w)),10240)
  record("Missing diary record in design, age 15+",sum(age & !(d$diary_link %in% TRUE) & is.finite(d$w)),5132)
  record("Positive secondary-only diaries",sum(eligible & care$D>0 & is.finite(d$w)),1103)
  record("Positive-event original PSUs",length(unique(d$ps[eligible & care$D>0 & is.finite(d$w)])),377)
  ages <- cut(d$s1q6,c(15,25,45,65,Inf),right=FALSE,labels=c("15-24","25-44","45-64","65+"))
  domains <- list(all=age,female=age & fem,male=age & male)
  for(g in levels(ages)) domains[[paste("age",g)]] <- age & ages==g
  for(g in 1:2) domains[[paste("residence",g)]] <- age & d$harvest_sector %in% g
  for(g in unique(na.omit(d$harvest_zone))) domains[[paste("zone",g)]] <- age & d$harvest_zone %in% g
  record("Male complete diaries in design",sum(eligible & male & is.finite(d$w)),4795)
  record("Female complete diaries in design",sum(eligible & fem & is.finite(d$w)),5445)
  record("Households with a complete diary in design",length(unique(d$hhid[eligible & is.finite(d$w)])),4700)
  flow_prop <- function(label,d,x,domain)
    report(label,ratio(d,x,domain),"percent",100,flow=TRUE)
  record("Missing or invalid roster age in design",sum(!nonneg(d$s1q6) & is.finite(d$w)))
  record("Age-eligible with invalid sex in design",sum(age & !sex & is.finite(d$w)))
  record("Roster age and module age gate disagree",sum(d$diary_link %in% TRUE &
    nonneg(d$s1q6) & ((d$s3cq1a %in% 1 & !age) | (d$s3cq1a %in% 2 & age)) & is.finite(d$w)))
  if(test) {
    for(g in c("female","male")) {
      flow_prop("Fixture complete coverage",d,rep(TRUE,nrow(d)),domains[[g]])
      row <- tail(estimates,1)[[1]]
      stopifnot(row$estimate==100,is.na(row$lower95),row$n==row$nonzero_n)
    }
    stopifnot(any(age & !(d$diary_link %in% TRUE)))
  }
  # One terminal status per current design-supported person. The first
  # applicable exclusion defines the partition, including unknown age/sex.
  reason <- rep("complete diary",nrow(d))
  reason[!valid_day] <- "incomplete slots"
  reason[!(d$s3cq1b %in% 1)] <- "self-response unconfirmed"
  reason[!(d$s3cq1a %in% 1)] <- "module eligibility unconfirmed"
  reason[!(d$diary_link %in% TRUE)] <- "absent diary"
  reason[!sex] <- "unresolved sex"
  reason[!age] <- "under age 15"
  reason[!nonneg(d$s1q6)] <- "unresolved age"
  stopifnot(identical(reason=="complete diary",as.logical(eligible)))
  flow_domains <- c(list(current_roster=rep(TRUE,nrow(d))),domains)
  losses <- lapply(names(flow_domains),function(g) {
    keep <- flow_domains[[g]] %in% TRUE & is.finite(d$w)
    t <- as.data.frame(table(reason=reason[keep]),stringsAsFactors=FALSE)
    data.frame(domain=rep(g,nrow(t)),reason=t$reason,n=t$Freq)
  })
  save_table(do.call(rbind,losses),"diary_flow_by_reason")
  for(g in names(domains)) {
    domain <- domains[[g]]
    flow_prop(paste("Diary linkage",g),d,d$diary_link %in% TRUE,domain)
    flow_prop(paste("Confirmed self-response among linked",g),d,self,domain & d$diary_link %in% TRUE)
    flow_prop(paste("Complete 24 slots among confirmed self",g),d,valid_day,domain & self)
    flow_prop(paste("Primary diary availability",g),d,eligible,domain)
    average(paste("Secondary-only care slots",g),d,care$D,eligible & domain)
  }
  sexgap <- function(label,y,domain,primary=FALSE) {
    F <- average(paste(label,"female"),d,y,domain & fem); M <- average(paste(label,"male"),d,y,domain & male)
    measure <- if(primary) "Primary: female minus male secondary-only care slots" else paste(label,"female minus male")
    report(measure,F,"slots per day",ref=M)
    F$m-M$m
  }
  gap <- sexgap("Secondary-only care",care$D,eligible,primary=TRUE)
  U <- sexgap("Any direct care",care$U,eligible); P <- sexgap("Primary direct care",care$P,eligible)
  same(gap,U-P); sexgap("Broad secondary-only care including domestic activity",broad$D,eligible)
  # A non-self/absent interview provides no eligible observed slots.
  lower <- ifelse(self,care$D,0)
  possible <- !valid & !inside(x,c(1,5,6))
  upper <- ifelse(self,care$D+rowSums(possible),24)
  for(bound in c("lower","upper")) {
    lo <- bound=="lower"
    report(paste("Roster sex gap",bound,"bound"),ratio(d,if(lo) lower else upper,age & fem),
      "slots per day",ref=ratio(d,if(lo) upper else lower,age & male))
  }
  for(k in c(5,6)) for(group in c("work","domestic","self-care","other")) {
    use <- switch(group,work=inside(x,2),domestic=inside(x,4),`self-care`=inside(x,3),other=!inside(x,2:4))
    average(paste("Secondary-only slots, recipient",k,"during",group),d,rowSums(care$only & inside(z,k) & use),eligible)
  }
  slots <- list()
  for(k in 1:24) for(s in 1:2) {
    a <- prop(paste("Secondary-only care in slot",k,"sex",s),d,care$only[,k],eligible & d$s1q2 %in% s)
    rr <- estimates[[length(estimates)]]
    slots[[length(slots)+1L]] <- data.frame(hour=(k+3)%%24,slot=k,sex=s,percent=rr$estimate)
  }
  tab <- do.call(rbind,slots); save_table(tab,"hourly_secondary_only")
  pdf(file.path(stage,"secondary_only_by_hour.pdf"),width=9,height=4)
  plot(1:24,rep(0,24),type="n",xaxt="n",ylim=c(0,max(c(1,tab$percent),na.rm=TRUE)),
    xlab="Diary slot start (local hour)",ylab="Percent with secondary-only direct care")
  axis(1,at=seq(1,24,2),labels=(seq(1,24,2)+3)%%24)
  for(s in 1:2) lines(1:24,tab$percent[tab$sex==s],type="o",col=c("#22618a","#b04832")[s])
  legend("topright",c("Male","Female"),lty=1,col=c("#22618a","#b04832"),bty="n"); dev.off()
  # Deletion estimates need only the two sex-specific PSU numerators and totals.
  deleted_mean <- function(domain) {
    i <- eligible & domain & is.finite(d$w)
    totals <- rowsum(cbind(wx=d$w[i]*care$D[i],w=d$w[i]),d$ps[i],reorder=FALSE)
    all <- matrix(0,nrow(psus),2); all[match(rownames(totals),psus$ps),] <- totals
    (sum(all[,1])-all[,1])/(sum(all[,2])-all[,2])
  }
  del <- deleted_mean(fem)-deleted_mean(male)
  positive_psus <- function(sex_domain) length(unique(d$ps[eligible & sex_domain & care$D>0 & is.finite(d$w)]))
  # Every one-PSU deletion must leave at least two positive PSUs per sex.
  support <- min(positive_psus(fem),positive_psus(male))
  ok_range <- support>=3L && all(is.finite(del))
  summary <- data.frame(full=if(support>=2L) gap else NA_real_,
    min=if(ok_range) min(del) else NA_real_,max=if(ok_range) max(del) else NA_real_,
    max_abs_change=if(ok_range) max(abs(del-gap)) else NA_real_,PSUs=length(del),
    status=if(ok_range) "estimated" else "insufficient support for deletion range")
  save_table(summary,"delete_one_PSU_influence")
  if (length(args)==4 || test) {
    path <- if(test) file.path(input,"dates.csv") else args[4]
    dates <- read.csv(path,colClasses=c(interview_local_date="character"))
    read_log[["dates"]] <<- data.frame(file=basename(path),md5=unname(tools::md5sum(path)))
    d <- join(d,dates,person_key,c("interview_local_date","basis_note"),"verified diary interview dates")
    date <- as.Date(d$interview_local_date,"%Y-%m-%d")
    ok <- is.finite(date) & !is.na(d$basis_note) & nzchar(trimws(d$basis_note))
    if(any(eligible & is.finite(d$w) & !ok)) stop("Missing verified local interview dates")
    day <- as.POSIXlt(date-1)$wday
    terms <- list(); support <- list()
    for(s in 1:2) for(j in 0:6) {
      tr <- ratio(d,care$D,eligible & d$s1q2 %in% s & day %in% j)
      support[[length(support)+1L]] <- data.frame(sex=s,weekday=j,n=length(tr$rows),PSUs=length(tr$ps),positive_PSUs=length(tr$event))
      terms[[length(terms)+1L]] <- tr
    }
    counts <- do.call(rbind,support); save_table(counts,"weekday_support")
    if(all(counts$positive_PSUs>=2)) {
      co <- rep(c(-1,1),each=7)/7
      contrast <- ratio(d,care$D,eligible)
      contrast$m <- sum(co*vapply(terms,`[[`,numeric(1),"m"))
      contrast$u <- Reduce("+",Map(function(t,w)t$u*w,terms,co))
      report("Weekday-standardised female minus male",contrast,"slots per day")
    } else writeLines("At least one sex-weekday has fewer than two positive-care PSUs.",file.path(stage,"weekday_limitation.txt"))
  } else writeLines("Household InterviewStart alone does not verify the diary date. Weekday standardisation withheld.",
                    file.path(stage,"weekday_limitation.txt"))
  if(test) {
    stopifnot(!valid_day[2],!valid_day[5],!valid_day[9],valid_day[12],
              care$only[3,5], !care$only[12,5], x[12,5]==6, z[12,5]==5,
              valid[3,1],valid[12,1],all(lower<=upper))
  }
}

# Standalone fictional fixture. Source records are written to R's temporary
# directory as SPSS files, so self-test exercises the actual reader and joins.
make_fixture <- function() {
  cv <- data.frame(hhid=1:48,cluster=rep(1:8,each=6),strata=rep(1:2,each=24),
    wt_cross_wave5=1+((1:48)%%3)/4,sector=1+(1:48)%%2,interview_result=1,zone=rep(1:2,each=24))
  save_sav <- function(name,x) haven::write_sav(x,file.path(input,paste0(name,".sav")))
  save_sav("secta_plantingw5",cv)
  p <- cv[rep(1:48,each=3),c("hhid","zone","sector")]
  p$indiv <- rep(1:3,48); p$NEWMEMBER <- as.numeric(p$indiv==3); p$s1q4 <- ifelse(p$NEWMEMBER==0,1,NA_real_)
  p$s1q2 <- 1+(p$hhid+p$indiv)%%2; p$s1q6 <- c(34,66,15)[p$indiv]
  p$s1q6[p$hhid==1 & p$indiv==1] <- 14

  cv$mmhh <- 1; cv$cluster <- cv$cluster+100
  cv$InterviewStart <- as.character(as.Date("2024-02-01")+cv$hhid%%7)
  save_sav("secta_harvestw5",cv)
  p$mm_respondent <- as.numeric(p$indiv==1)
  save_sav("sect1_harvestw5",p)

  d <- p[person_key]; id <- seq_len(nrow(d))
  d$s3cq1a <- as.numeric(p$s1q6>=15); d$s3cq1b <- 1
  for(k in 1:24) {
    prim <- if(k<4) rep(1,nrow(d)) else ifelse((id+k)%%5==0,5,2)
    if(k==5) prim <- ifelse(id%%4==0,6,2)
    gate <- ifelse(prim==1,ifelse(id%%2==0,2,NA_real_),ifelse(id%%3==0 & k%%5==0,1,2))
    d[[paste0("s3cq2a_",k)]] <- prim; d[[paste0("s3cq3a_",k)]] <- gate
    d[[paste0("s3cq3b_",k)]] <- ifelse(gate %in% 1,5,NA_real_)
  }
  d$s3cq3a_6[2] <- 1; d$s3cq3b_6[2] <- NA_real_
  save_sav("sect3c_harvestw5",d[-c(5,9),])
  dates <- p[person_key]; dates$interview_local_date <- cv$InterviewStart[match(p$hhid,cv$hhid)]
  dates$basis_note <- "Synthetic verified module date"; write.csv(dates,file.path(input,"dates.csv"),row.names=FALSE)
}

run <- function() {
  if(test) {
    input <<- tempfile(paste0(study,"_fictional_")); dir.create(input)
    on.exit(unlink(input,recursive=TRUE),add=TRUE)
    make_fixture()
    destination <- file.path(input,"synthetic_results")
  } else {
    input <<- normalizePath(args[2],mustWork=TRUE)
    if(!dir.exists(input)) stop("Expected a release directory")
    destination <- path.expand(args[3])
  }
  if(file.exists(destination)) stop("Output already exists. Supply a new directory.")
  parent <- dirname(destination)
  if(!dir.exists(parent) && !dir.create(parent,recursive=TRUE)) stop("Cannot create output parent")
  stage <<- tempfile(paste0(".",study,"_"),tmpdir=parent)
  if(!dir.create(stage,mode="0700")) stop("Cannot create staging directory")
  on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE),add=TRUE)
  diagnose <- function(e) {
    if (!test) {
      folder <- paste0(destination,"_diagnostics")
      if (file.exists(folder)) folder <- tempfile(paste0(basename(folder),"_"),tmpdir=parent)
      if (dir.create(folder,mode="0700")) {
        message("Failure diagnostics: ",folder)
        if(length(checks)) write.csv(do.call(rbind,checks),file.path(folder,"checks.csv"),row.names=FALSE)
        writeLines(conditionMessage(e),file.path(folder,"failure.txt"))
      }
    }
    stop(conditionMessage(e),call.=FALSE)
  }
  tryCatch({
  init_frame()
  if(test && study!="F42") check_engine()
  analyse()
  },error=diagnose)
  save_table(do.call(rbind,checks),"denominator_checks")
  save_table(do.call(rbind,linkage),"linkage")
  save_table(do.call(rbind,read_log),"input_manifest")
  # Freeze a per-study snapshot of the investigator-maintained history.
  history_path <- Sys.getenv("GHS_STUDY_HISTORY_CSV")
  history <- data.frame(study=study,date_utc="2026-12-11",event="protocol amendment",
    inspection_stage="before primary analysis",detail="Pre-analysis reporting and audit revision",
    basis="Final pre-analysis check",stringsAsFactors=FALSE)
  if (nzchar(history_path)) {
    ledger <- read.csv(history_path,colClasses="character",na.strings=character())
    stopifnot(all(names(history) %in% names(ledger)))
    history <- ledger[ledger$study %in% c(study,"ALL"),names(history),drop=FALSE]
    if(!nrow(history)) stop("Study history contains no entries for ",study)
  }
  save_table(history,"study_history")
  save_table(history[history$event=="deviation",,drop=FALSE],"deviation_log")
  est <- do.call(rbind,estimates)
  primary <- est$measure=="Primary: female minus male secondary-only care slots"
  stopifnot(sum(primary)==1)
  est$estimand_id <- ifelse(primary,"F15_PRIMARY",NA_character_)
  save_table(est,"survey_estimates")
  inspected <- history$event=="first primary contrast inspection"
  if (sum(inspected)>1) stop("Duplicate first-inspection entry")
  if (any(inspected)) {
    entry <- history[inspected,]
    if(is.na(as.Date(entry$date_utc,format="%Y-%m-%d")) || !nzchar(trimws(entry$detail)) || !nzchar(trimws(entry$basis)))
      stop("First-inspection record requires a verified date and source")
    save_table(entry,"first_primary_contrast_inspection")
  } else writeLines("First inspection of the primary contrast has no investigator entry. The 7 December feasibility audit examined occurrence counts. Enter the actual date, investigator and basis in the maintained study history when known.",
    file.path(stage,"first_outcome_inspection.txt"))
  writeLines(c(paste("Study",study),"Nigeria GHS-Panel Wave 5 v03",
    paste("Execution time (UTC)",format(Sys.time(),tz="UTC",usetz=TRUE)),
    paste("Synthetic fixture",test),paste("haven",packageVersion("haven")),
    "Outputs are internal aggregate results. Review cells against the provider disclosure rules before release.",
    capture.output(sessionInfo())),file.path(stage,"run_record.txt"))
  if(file.exists(destination) || !file.rename(stage,destination)) stop("Could not commit completed outputs")
  message(if(test) paste(study,"synthetic end-to-end checks passed") else paste("Completed",study,"in",destination))
}
run()
