#!/usr/bin/env Rscript
# Usage: Rscript F15_Figure_1_R2.R [DISPLAY_CSV] [OUTPUT_PDF]
# Base R only. With no arguments the script uses its folder or the working
# directory when sourced interactively. The star positions come from the CSV.
draw_F15 <- function(input, output) {
  a <- read.csv(input, stringsAsFactors=FALSE, na.strings=c("","NA"))
  required <- c("measure","n","unit","estimate","lower95","upper95","start_hour",
                "event_psu_band","ci_width_pp","status")
  stopifnot(all(required %in% names(a)), !anyDuplicated(a$measure),
            sum(startsWith(a$measure,"Secondary-only care in slot "))==48L)
  slots <- seq_len(24)
  hour <- (slots + 3L) %% 24L
  series <- lapply(1:2,function(s) {
    idx <- match(paste("Secondary-only care in slot",slots,"sex",s), a$measure)
    stopifnot(!anyNA(idx))
    v <- a[idx,]
    stopifnot(all(v$unit=="percent"), all(v$n==c(4795,5445)[s]),
              all(v$start_hour==sprintf("%02d:00",hour)))
    visible <- v$status=="estimated"
    protected <- v$status=="Complementary suppression for display"
    sparse <- v$status=="sparse; internal counts only"
    stopifnot(all(protected==(hour %in% c(22,23))), all(sparse==(hour<4)),
              all(visible==!(protected | sparse)), all(is.na(v$event_psu_band[!visible])),
              all(v$event_psu_band[visible] %in% c("2 to 4","5 or more")))
    for(nm in c("estimate","lower95","upper95","ci_width_pp"))
      stopifnot(all(is.na(v[[nm]])==!visible),all(is.finite(v[[nm]][visible])))
    q <- v[visible,]
    stopifnot(all(q$lower95<=q$estimate & q$estimate<=q$upper95),
              all(q$lower95>=0 & q$upper95<=6),
              all(abs(q$upper95-q$lower95-q$ci_width_pp)<0.00000051))
    v
  })
  stopifnot(normalizePath(input)!=normalizePath(output,mustWork=FALSE))
  pdf(output,width=8.1,height=3.45,family="Helvetica",useDingbats=FALSE)
  on.exit(dev.off(),add=TRUE)
  par(mar=c(3.2,3.8,0.6,0.8),mgp=c(2.15,0.65,0),tcl=-.2,xaxs="i",yaxs="i",las=1)
  plot(1:24,rep(0,24),type="n",axes=FALSE,xlim=c(.5,24.5),ylim=c(0,6),xlab="Start of diary interval (local time)",ylab="Diaries with secondary-only care (%)",cex.lab=.95)
  rect(18.5,0,20.5,6,col="grey88",border=NA)
  rect(20.5,0,24.5,6,col="grey95",border=NA)
  segments(0.5,0:6,18.5,0:6,col="grey87",lwd=.8)
  axis(1,at=seq(1,24,2),labels=sprintf("%02d:00",(seq(1,24,2)+3)%%24),cex.axis=.82)
  axis(2,at=0:6,cex.axis=.9)
  text(19.5,3,"Complementary",srt=90,cex=.84,col="grey26")
  text(22.5,3,"Sparse\nsupport",cex=.87,col="grey26")
  for(s in 1:2){
   v <- series[[s]]
   i <- which(v$status=="estimated")
   x<-i+ifelse(s==1,.065,-.065)
   ink<-c("grey40","black")[s]
   segments(x,v$lower95[i],x,v$upper95[i],col=ink,lwd=1.1)
   lines(x,v$estimate[i],col=ink,lwd=1.5,lty=c(2,1)[s])
   points(x,v$estimate[i],bg=c("white","black")[s],col=ink,pch=c(22,21)[s],cex=.77)
   flag <- which(v$event_psu_band[i]=="2 to 4")
   if(length(flag)) text(x[flag],v$upper95[i[flag]]+.19,"*",cex=1.1)
  }
  legend(7,5.9,c("Female","Male"),lty=c(1,2),col=c("black","grey40"),pt.bg=c("black","white"),pch=c(21,22),lwd=1.5,bty="n",cex=.91,horiz=TRUE)
  invisible(lapply(series,function(v) v$start_hour[which(v$event_psu_band=="2 to 4")]))
}
local({
  arg <- if (interactive()) character() else commandArgs(trailingOnly=TRUE)
  script <- grep("^--file=",commandArgs(),value=TRUE)
  base <- if (!interactive() && length(script)) dirname(normalizePath(sub("^--file=","",script[1]))) else getwd()
  input <- if (length(arg)) arg[1] else file.path(base,"F15_Aggregate_estimates_R2.csv")
  output <- if (length(arg)>1) arg[2] else file.path(base,"F15_Figure_1_R2.pdf")
  draw_F15(input,output)
})
