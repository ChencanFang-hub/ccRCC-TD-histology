# Cohort counts. Only time order and the 24-month event indicator are needed.
root="reproduce/TableS2/source"
x=read.delim(file.path(root,"followup.tsv"))
ref=read.delim(file.path(root,"b_scoring.tsv"),check.names=FALSE)
ep=read.delim(file.path(root,"c_endpoints.tsv"),check.names=FALSE)
cohorts=c("TCGA","CPTAC","SORCE","Korea","Scotland")
tab=do.call(rbind,lapply(cohorts,function(k){
  a=subset(x,cohort==k)
  data.frame(cohort=k,patients=nrow(a),events=sum(a$event),events24=sum(a$event_24),
             TD_high=sum(a$TD_high),Angio26_high=sum(a$Angio26_high))
}))
stopifnot(nrow(x)==1360,all(tab$patients==ref[[2]]),all(tab$TD_high==ref[[7]]),
          all(tab$Angio26_high==ref[[10]]),all(tab$events==ep[[4]][c(2,3,6,7,8)]),
          all(tab$events24==ep[[5]][c(2,3,6,7,8)]))
print(tab)
out=commandArgs(TRUE)[1]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.table(tab,file.path(out,"S2_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
