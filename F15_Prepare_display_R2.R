#!/usr/bin/env Rscript
# F15 • revision 2. Use the private aggregate survey_estimates.csv from F15.R.
# Usage: Rscript F15_Prepare_display_R2.R INPUT_CSV [NEW_CSV]
# This release rule applies only to the reviewed Wave 5 output.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) stop("Supply the internal estimates file and optionally a NEW display path.")
out <- if (length(args) == 2) args[2] else "F15_Aggregate_estimates_R2.csv"
if (file.exists(out)) stop("Choose a new output file.")
# Keep numeric fields as strings to preserve the original decimal representation.
z <- read.csv(args[1], colClasses="character", na.strings=NULL, check.names=FALSE)
keep <- c("measure","unit","n","households","PSUs","estimate","lower95","upper95","status","estimand_id")
stopifnot(nrow(z)==145L, !anyDuplicated(z$measure), all(c(keep,"nonzero_PSUs","zero_PSUs") %in% names(z)),
          sum(z$estimand_id == "F15_PRIMARY")==1L)
a <- z[,keep]
a$start_hour <- a$event_psu_band <- a$ci_width_pp <- ""
hourly <- grep("^Secondary-only care in slot ",a$measure)
stopifnot(length(hourly)==48L)
for (s in 1:2) {
  key <- paste("Secondary-only care in slot",1:24,"sex",s)
  pos <- match(key,a$measure)
  stopifnot(!anyNA(pos), all(a$unit[pos]=="percent"), all(a$n[pos]==c("4795","5445")[s]))
  start <- (1:24+3L) %% 24L
  a$start_hour[pos] <- sprintf("%02d:00",start)
  events <- as.integer(z$nonzero_PSUs[pos])
  others <- as.integer(z$zero_PSUs[pos])
  sparse <- events < 2 | others < 2
  protect <- start %in% c(22,23)
  show <- !(sparse | protect)
  # Fail closed if eligibility changes. A different run needs its own disclosure review.
  stopifnot(all(sparse == (start < 4)),all(a$status[pos[!sparse]]=="estimated"),
            all(a$status[pos[sparse]]=="sparse; internal counts only"),
            all(a[pos[sparse],c("estimate","lower95","upper95")]==""))
  a[pos[protect],c("estimate","lower95","upper95")] <- ""
  a$status[pos[protect]] <- "Complementary suppression for display"
  j <- pos[show]
  a$event_psu_band[j] <- ifelse(events[show] <= 4L,"2 to 4","5 or more")
  width <- as.numeric(a$upper95[j])-as.numeric(a$lower95[j])
  stopifnot(all(is.finite(width)),all(width>0))
  a$ci_width_pp[j] <- sprintf("%.6f",width)
}
stopifnot(sum(a$estimate=="")==12L, sum(a$lower95!="")==103L, sum(a$upper95!="")==103L,
          all(a$event_psu_band[a$estimate==""]==""))
write.csv(a,out,row.names=FALSE,na="")
