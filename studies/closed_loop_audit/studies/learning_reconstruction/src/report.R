args0<-commandArgs(FALSE);script<-sub('^--file=','',args0[grepl('^--file=',args0)])
root<-normalizePath(file.path(dirname(script),'..'))
smoke<-'smoke' %in% commandArgs(TRUE);outdir<-file.path(root,if(smoke)'outputs/smoke_summary' else 'outputs');dir.create(outdir,showWarnings=FALSE)
d<-read.csv(file.path(root,if(smoke)'outputs/smoke_combined.csv' else 'outputs/all_replications.csv'))
d$recovery_all<-ifelse(d$kind=='selection',ifelse(d$valid==1,d$correct,0),NA_real_)
d$invalid_rate<-1-d$valid
metrics<-c('recovery_all','correct','test_logloss','brier','state_rmse','prob_rmse','calibration_error','boundary','near_tie','parameter_abs_error','invalid_rate')
keys<-c('family','environment','adaptivity','kind','spec')
mc<-function(x){x<-x[is.finite(x)];c(n=length(x),mean=if(length(x))mean(x) else NA_real_,mcse=if(length(x)>1)sd(x)/sqrt(length(x)) else NA_real_)}
groups<-split(d,interaction(d[keys],drop=TRUE));out<-list();k<-0
for(g in groups)for(m in metrics){k<-k+1;s<-mc(g[[m]]);out[[k]]<-cbind(g[1,keys],data.frame(metric=m,n_total=nrow(g),n_metric=s[1],mean=s[2],mcse=s[3]))}
summary<-do.call(rbind,out);write.csv(summary,file.path(outdir,'cell_summary.csv'),row.names=FALSE,na='NaN')
# Paired policy contrasts, including failures in unconditional recovery.
l<-d[d$adaptivity==0,];h<-d[d$adaptivity==.7,];pair<-merge(l,h,by=c('rep','family','environment','kind','spec'),suffixes=c('_random','_adaptive'))
stopifnot(nrow(pair)==if(smoke)144 else 14400)
pg<-split(pair,interaction(pair[c('family','environment','kind','spec')],drop=TRUE));out<-list();k<-0
for(g in pg)for(m in metrics){k<-k+1;s<-mc(g[[paste0(m,'_adaptive')]]-g[[paste0(m,'_random')]]);out[[k]]<-cbind(g[1,c('family','environment','kind','spec')],data.frame(metric=m,n_pairs_total=nrow(g),n_pairs_metric=s[1],difference=s[2],mcse=s[3]))}
contrasts<-do.call(rbind,out);write.csv(contrasts,file.path(outdir,'paired_policy_contrasts.csv'),row.names=FALSE,na='NaN')
# Within-dataset diagnostic excess loss and error relative to known-truth oracle.
z<-d[d$kind=='diagnostic',];o<-z[z$spec=='oracle',];p<-merge(z,o,by=c('rep','family','environment','adaptivity'),suffixes=c('','_oracle'))
out<-list();k<-0
for(g in split(p,interaction(p[c('family','environment','adaptivity','spec')],drop=TRUE)))for(m in c('test_logloss','brier','state_rmse','prob_rmse')){
 k<-k+1;s<-mc(g[[m]]-g[[paste0(m,'_oracle')]]);out[[k]]<-cbind(g[1,c('family','environment','adaptivity','spec')],data.frame(metric=m,n=s[1],difference=s[2],mcse=s[3]))
}
write.csv(do.call(rbind,out),file.path(outdir,'diagnostic_oracle_contrasts.csv'),row.names=FALSE)
# Independent long-table summary consistency identities.
stopifnot(sum(d$valid==0)==sum((summary[summary$metric=='invalid_rate',]$mean)*(if(smoke)4 else 400)))
sel<-summary[summary$kind=='selection' & summary$metric=='recovery_all',c(keys,'n_total','mean','mcse')]
write.csv(sel,file.path(outdir,'recovery_table.csv'),row.names=FALSE)
lines<-c('# Extension results','',paste('Generated datasets:',length(unique(paste(d$rep,d$family,d$environment,d$adaptivity)))),paste('Analysis rows:',nrow(d)),paste('Invalid analyses:',sum(d$valid==0)),'','Full precision cell estimates, denominators and Monte Carlo SEs are in cell_summary.csv; paired differences in paired_policy_contrasts.csv.','',capture.output(print(sel,row.names=FALSE)))
writeLines(lines,file.path(outdir,'RESULTS.md'))
# Base-R vector figure; replication-level estimates with ±1.96 Monte Carlo SE.
pdf(file.path(outdir,'recovery.pdf'),width=10,height=7)
par(mfrow=c(2,2),mar=c(7,4,3,1))
for(f in c('fixed','uncertainty'))for(e in c('constant','changing')){
 q<-sel[sel$family==f & sel$environment==e,];specs<-c('exact_correct_response','noisy_correct_response','exact_wrong_response','noisy_wrong_response')
 plot(NA,xlim=c(.7,4.3),ylim=c(0,1),xaxt='n',xlab='',ylab='Generating-family recovery',main=paste(f,e))
 axis(1,1:4,c('Exact / correct','Noisy / correct','Exact / wrong','Noisy / wrong'),las=2)
 for(a in c(0,.7)){v<-q[q$adaptivity==a,];v<-v[match(specs,v$spec),];x<-1:4+if(a==0)-.07 else .07;col<-if(a==0)'#444444' else '#0072B2';points(x,v$mean,pch=if(a==0)16 else 17,col=col);arrows(x,pmax(0,v$mean-1.96*v$mcse),x,pmin(1,v$mean+1.96*v$mcse),angle=90,code=3,length=.035,col=col)}
 legend('bottomleft',c('Random','Adaptive'),col=c('#444444','#0072B2'),pch=c(16,17),bty='n',cex=.8)
}
dev.off()
cat('summary_rows=',nrow(summary),' policy_contrasts=',nrow(contrasts),'\n')
checks<-list()
for(stem in c('cell_summary','paired_policy_contrasts','diagnostic_oracle_contrasts')){
 x<-read.csv(file.path(outdir,paste0(stem,'.csv')));y<-read.csv(file.path(outdir,paste0(stem,'_julia.csv')))
 keys<-intersect(c('family','environment','adaptivity','kind','spec','metric'),names(x))
 z<-merge(x,y,by=keys,suffixes=c('_R','_Julia'));stopifnot(nrow(z)==nrow(x),nrow(x)==nrow(y))
 for(k in setdiff(names(x),keys)){
  a<-z[[paste0(k,'_R')]];b<-z[[paste0(k,'_Julia')]];ok<-identical(is.na(a),is.na(b));delta<-if(any(is.finite(a)))max(abs(a-b),na.rm=TRUE) else 0
  checks[[length(checks)+1]]<-data.frame(table=stem,metric=k,passed=ok&&delta<1e-10,max_abs_error=delta)
 }
}
checks<-do.call(rbind,checks);write.csv(checks,file.path(root,if(smoke)'validation/smoke_summary_checks.csv' else 'validation/independent_summary_checks.csv'),row.names=FALSE)
stopifnot(all(checks$passed));cat('independent summary checks=',nrow(checks),' passed\n')
