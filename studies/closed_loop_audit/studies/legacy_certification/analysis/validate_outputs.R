args<-commandArgs(TRUE);p<-args[1];old<-args[2];checks<-list()
for(f in list.files(file.path(p,"validation"),pattern="_fits.csv$",full.names=TRUE)){
 d<-read.csv(f);checks[[length(checks)+1]]<-data.frame(check=basename(f),count=nrow(d),max_difference=max(d$score),pass=all(tolower(as.character(d$valid))=="true"))
}
for(f in list.files(file.path(p,"outputs"),pattern="replications.*csv$",full.names=TRUE)){
 if(grepl("summary",f))next
 orig<-file.path(old,basename(f));if(!file.exists(orig)||grepl("dynamic|stress",f))next
 d<-read.csv(f);o<-read.csv(orig);stopifnot(nrow(d)==nrow(o));ks<-intersect(c("estimate","truth","se","df"),names(d));err<-max(abs(as.matrix(d[ks])-as.matrix(o[ks])),na.rm=TRUE)
 checks[[length(checks)+1]]<-data.frame(check=paste0("full_rerun_",basename(f)),count=nrow(d),max_difference=err,pass=err<1e-10)
}
for(f in list.files(file.path(p,"outputs"),pattern="_summary.csv$",full.names=TRUE)){
 s<-read.csv(f);d<-read.csv(sub("_summary.csv$",".csv",f));keys<-intersect(c("architecture","adaptivity","n_people","context_strength","proxy_r2","estimator","parameter","mechanism","observation_strength"),names(d))
 for(i in 1:nrow(s)){
  k<-rep(TRUE,nrow(d));for(key in keys)k<-k&(if(is.na(s[[key]][i]))is.na(d[[key]]) else !is.na(d[[key]])&d[[key]]==s[[key]][i]);a<-d[k,];good<-is.finite(a$se);if("converged"%in%names(a))good<-good&a$converged%in%c(1,TRUE,"true");g<-a[good,];tr<-if("truth"%in%names(g))g$truth else 0;b<-g$estimate-tr
  err<-max(abs(c(mean(g$estimate)-s$estimate[i],mean(b)-s$bias[i],sd(b)/sqrt(nrow(g))-s$bias_mcse[i],sd(g$estimate)-s$sd[i])),na.rm=TRUE)
  checks[[length(checks)+1]]<-data.frame(check=paste0("summary_",basename(f),"_",i),count=nrow(a),max_difference=err,pass=err<1e-10&&nrow(g)==s$valid[i]&&nrow(a)==s$total[i])
 }
}
# Audit exactly what is approximated: df is Satterthwaite; the numerical t quantile
# uses the original third-order expansion. Record the full df range and error.
tables<-list()
for(f in list.files(file.path(p,"validation"),pattern="_df.csv$",full.names=TRUE)){
 d<-read.csv(f)$df;v<-pmax(d,4.01);z<-qnorm(.975);approx<-z+(z^3+z)/(4*v)+(5*z^5+16*z^3+3*z)/(96*v^2)+(3*z^7+19*z^5+17*z^3-15*z)/(384*v^3)
 tables[[length(tables)+1]]<-data.frame(study=basename(f),count=length(d),min_df=min(d),max_df=max(d),df_floor_count=sum(d<4.01),max_quantile_error=max(abs(approx-qt(.975,d))))
}
write.csv(do.call(rbind,tables),file.path(p,"validation/t_quantile_audit.csv"),row.names=FALSE)
x<-do.call(rbind,checks);write.csv(x,file.path(p,"validation/full_output_R_checks.csv"),row.names=FALSE);cat("Checks",nrow(x),"passed",sum(x$pass),"\n");if(!all(x$pass))print(x[!x$pass,]);stopifnot(all(x$pass));writeLines(capture.output(sessionInfo()),file.path(p,"validation/full_output_R_session.txt"))
