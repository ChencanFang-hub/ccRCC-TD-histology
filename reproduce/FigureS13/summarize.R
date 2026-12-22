# Reconstruct S13G medians and percentile limits from held-out scores.
r <- read.delim("reproduce/FigureS13/source/S13G_repetitions.tsv")
x <- subset(r,design=="held_out" & !as.logical(clip))
source("reproduce/FigureS13/replicate.R")
by_cell <- split(x,interaction(x$cohort,x$method,x$k,drop=TRUE))
out <- do.call(rbind,lapply(by_cell,function(z) {
  stopifnot(nrow(z)==50,length(unique(z$rep))==50)
  do.call(rbind,lapply(c("agree_full","HR_24_high_point","prop_high","rho_angio"),function(m) {
    a <- quantile(z[[m]],c(.025,.5,.975),na.rm=TRUE)
    data.frame(cohort=z$cohort[1],method=z$method[1],k=z$k[1],metric=m,
               median=a[2],lower=a[1],upper=a[3],row.names=NULL)
  }))
}))
stopifnot(nrow(out)==108)
write.table(out,commandArgs(TRUE)[1],sep="\t",row.names=FALSE,quote=FALSE)
