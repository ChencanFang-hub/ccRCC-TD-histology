# Recover Figure S13G from held-out scores, without patient identifiers or dates.
suppressPackageStartupMessages(library(survival))
patients <- read.delim("reproduce/TableS4/independent.tsv")
pred <- read.delim("reproduce/Figure6/heldout.tsv")
offsets <- read.delim("reproduce/FigureS13/source/S13G_offsets.tsv")
cutoff <- 0.1600802241730675
pred <- cbind(pred, patients[pred$row, c("cohort","order24","event24","stratum","TD_native","Angio26")])
pred <- merge(pred, offsets, by=c("cohort","k","rep"), sort=FALSE)
stopifnot(nrow(pred)==104850L, nrow(offsets)==450L)
pred$shift <- pred$TD_native + pred$shift_amount
split_results <- lapply(split(pred, interaction(pred$cohort, pred$k, pred$rep)), function(a) {
  stopifnot(!anyDuplicated(a$row), nrow(a)+a$k[1]==sum(patients$cohort==a$cohort[1]))
  do.call(rbind, lapply(c("shift","plain","weighted"), function(m) {
    high <- as.integer(a[[m]]>cutoff)
    # Suppress a non-estimable coefficient if a draw gives separation.
    hr <- tryCatch({
      fit <- coxph(Surv(order24,event24) ~ high + strata(stratum), data=a, ties="efron")
      if(is.finite(coef(fit)[1])) unname(exp(coef(fit)[1])) else NA_real_
    }, warning=function(w) NA_real_)
    data.frame(cohort=a$cohort[1], k=a$k[1], rep=a$rep[1], method=m,
               agree_full=mean(high==a$weighted_full_high),
               HR_24_high_point=hr, prop_high=mean(high),
               rho_angio=cor(a[[m]],a$Angio26,method="spearman"))
  }))
})
recalculated <- do.call(rbind, split_results)
key <- c("cohort","k","rep","method")
both <- merge(x, recalculated, by=key, suffixes=c(".reported",".computed"))
stopifnot(nrow(both)==1350L, !anyDuplicated(both[key]))
for (v in c("agree_full","HR_24_high_point","prop_high","rho_angio")) {
  observed <- both[[paste0(v,".computed")]]
  expected <- both[[paste0(v,".reported")]]
  err <- max(abs(observed-expected),na.rm=TRUE)
  cat("S13G",v,"valid",sum(!is.na(observed)),"maximum absolute error",err,"\n")
  stopifnot(all(is.na(observed)==is.na(expected)),err<1e-8)
}
x <- recalculated
