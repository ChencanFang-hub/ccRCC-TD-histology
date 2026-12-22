# Run from the checkout root. Each measurement is one biological profile.
r=read.delim("reproduce/TableS3/source/scores.tsv")
s=read.delim("reproduce/TableS3/source/contrasts.tsv",check.names=FALSE)
z=list()
for(i in seq_len(nrow(s))) for (j in c("T","D")){
 h=r[r$contrast_id==s[i,'Contrast ID'] & r$readout==j,]
 h$group=factor(h$group,levels=c('control','perturbation'))
 stopifnot(sum(h$group=='control')==s[i,'Controls (n)'],sum(h$group=='perturbation')==s[i,'Perturbed (n)'])
 fit=if(s[i,'Model terms']=='Group') lm(value~group,h) else lm(value~factor(block)+group,h)
 b=coef(fit)['groupperturbation']
 stopifnot(abs(b-s[i,paste('Δ',j,'program')])<1e-10,fit$df.residual==s[i,'Residual df'])
 p=s[i,paste0(j,' program, p')]
 if(fit$df.residual==0) stopifnot(p=='—') else stopifnot(abs(summary(fit)$coefficients['groupperturbation',4]-as.numeric(p))<1e-9)
 z[[length(z)+1]]=data.frame(dataset=s[i,'Accession'],program=j,id=h$contrast_id[1],effect=b,df=fit$df.residual,p=p)
}
stopifnot(length(z)==122)
print(table(s[,'Figure 3C'],s[,'Model terms']))

out=commandArgs(TRUE)[1]
dir.create(out,showWarnings=FALSE,recursive=TRUE)
write.table(do.call(rbind,z),file.path(out,"S3_effects.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
