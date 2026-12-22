# Root directory is the project checkout. Event times are order-preserving through 24 months.
suppressPackageStartupMessages(library(survival))
options(digits = 16)
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_result <- function(x, name) {
  print(x)
  write.table(x, file.path(out, paste0(name, ".tsv")), sep="\t", row.names=FALSE, quote=FALSE)
}
d <- read.delim("reproduce/TableS4/independent.tsv")
stopifnot(nrow(d)==799, sum(d$event24)==122, sum(d$TD_high)==250)
fits <- lapply(c("TD_z", "TD_high"), function(v) {
  fit <- coxph(Surv(order24, event24) ~ value + strata(stratum),
               data=transform(d, value=d[[v]]))
  data.frame(contrast=v, n=fit$n, events=fit$nevent, high_n=sum(d$TD_high),
             high_events=sum(d$TD_high*d$event24), HR=exp(coef(fit)),
             lo=exp(confint(fit))[1], hi=exp(confint(fit))[2], p=summary(fit)$coefficients[1,5])
})
save_result(do.call(rbind, fits), "S4A")
w <- read.delim("resources/combined.tsv")
lp <- (d$TD-w$mean_TD)/w$SD_TD*w$beta_TD +
      (d$Angio26_model-w$mean_Angio26)/w$SD_Angio26*w$beta_Angio26
d$combined <- ave((lp-w$mean_LP)/w$SD_LP, d$cohort, FUN=function(x) as.numeric(scale(x)))
concordance_models <- function(data, predictors) {
  strata <- factor(data$stratum, levels=c("Korea","Scotland","SORCE:A","SORCE:B","SORCE:C"))
  s <- as.integer(strata)
  blocks <- split(seq_len(nrow(data)), strata)
  y <- with(data,Surv(order24,event24))
  x <- as.matrix(data[,c("eligible","TD_z","Angio26","combined")])
  trial <- function(ix) {
    yy <- y[ix,,drop=FALSE]
    ss <- s[ix]
    vapply(c(list(base="eligible"),predictors), function(cols) {
      xx <- x[ix,cols,drop=FALSE]
      fit <- coxph.fit(xx,yy,strata=ss,offset=NULL,init=NULL,control=coxph.control(),
                       weights=NULL,method="efron",rownames=NULL)
      unname(concordancefit(yy,fit$linear.predictors,strata=ss,reverse=TRUE,timefix=FALSE)$concordance)
    },numeric(1))
  }
  point <- trial(seq_len(nrow(data)))
  set.seed(20261221)
  boot <- replicate(1000, trial(unlist(lapply(blocks,function(q) q[sample.int(length(q),replace=TRUE)]))))
  do.call(rbind,lapply(names(predictors), function(name) {
    ci <- quantile(boot[name,]-boot["base",],c(.025,.975))
    data.frame(model=name,n=nrow(data),events=sum(data$event24),base_C=point[1],C=point[name],
               delta_C=point[name]-point[1],lo=ci[1],hi=ci[2],row.names=NULL)
  }))
}
results <- rbind(concordance_models(d,list(TD=c("eligible","TD_z"),Angio26=c("eligible","Angio26"),
                              joint=c("eligible","Angio26","TD_z"))),
                 concordance_models(d[order(d$frozen_order),],list(fixed=c("eligible","combined"))))
save_result(results,"S4B")
groups <- read.delim("reproduce/TableS4/eligible.tsv")
risk <- function(x) {
  if (!nrow(x)) return(c(NA_real_,NA_real_))
  tab <- tabulate(x$order24)
  n <- rev(cumsum(rev(tab)))
  k <- tabulate(x$order24[x$event24==1],nbins=length(n))
  keep <- k>0
  if (any(k[keep]==n[keep])) return(c(1,0))
  surv <- prod(1-k[keep]/n[keep])
  c(1-surv,surv^2*sum(k[keep]/n[keep]/(n[keep]-k[keep])))
}
cells <- list()
for (m in unique(groups$metric)) {
  p <- subset(groups,metric==m)
  weights <- prop.table(table(p$cohort))
  for (lo in 0:1) for (td in 0:1) {
    x <- subset(p,vascular_low==lo & TD_high==td)
    est <- sapply(names(weights),function(v) risk(x[x$cohort==v,]))
    mu <- sum(weights*est[1,])
    half <- qnorm(.975)*sqrt(sum(weights^2*est[2,]))
    cells[[length(cells)+1]] <- data.frame(metric=m,vascular_low=lo,TD_high=td,n=nrow(x),
        events=sum(x$event24),risk=mu,lower=mu-half,upper=mu+half)
  }
}
save_result(do.call(rbind,cells),"S4C")
source("reproduce/Figure6/transfer.R")
