# Called by Table S4. Each split is evaluated in the unselected holdout for
# agreement, and in eligible holdouts for the standardized low-angiogenesis contrast.
calls <- read.delim("reproduce/Figure6/heldout.tsv")
cutoff <- 0.1600802241730675
contrast <- function(x, td, low) {
  rates <- sapply(split(seq_len(nrow(x)),x$cohort),function(i) {
    j <- i[x$eligible[i]==1]
    k <- j[low[j]]
    c(length(j),risk(x[k[td[k]],])[1]-risk(x[k[!td[k]],])[1])
  })
  weighted.mean(rates[2,],rates[1,])
}
native_low <- d$Angio26<=ave(d$Angio26,d$cohort,FUN=median)
primary <- contrast(d,d$TD_high==1,native_low)
runs <- lapply(split(calls,interaction(calls$k,calls$rep)),function(z) {
  left <- d[z$row,]
  ref <- d[-z$row,]
  stopifnot(!anyDuplicated(z$row),all(table(ref$cohort)==z$k[1]))
  lower <- left$Angio26<=tapply(ref$Angio26,ref$cohort,median)[left$cohort]
  full_low <- native_low[z$row]
  hi <- z$plain>cutoff
  whole <- z$plain_full_high==1
  agree <- tapply(hi==whole & lower==full_low,left$cohort,mean)
  c(k=z$k[1],rep=z$rep[1],agree,local_RD=contrast(left,hi,lower),
    full_RD=contrast(left,whole,full_low),primary=primary)
})
runs <- as.data.frame(do.call(rbind,runs))
stopifnot(nrow(runs)==150)
write.table(runs,file.path(out,"transfer.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
res <- lapply(split(runs,runs$k),function(z) {
  data.frame(k=z$k[1],draws=nrow(z),SORCE=median(z$SORCE),Korea=median(z$Korea),
    Scotland=median(z$Scotland),local_pp=100*median(z$local_RD),
    lower_pp=100*quantile(z$local_RD,.025),upper_pp=100*quantile(z$local_RD,.975),
    full_pp=100*median(z$full_RD),primary_pp=100*primary,eligible=sum(d$eligible))
})
save_result(do.call(rbind,res),"S4D")
