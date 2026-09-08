args<-commandArgs(TRUE);p<-args[1];d<-read.csv(file.path(p,"replications.csv"));s<-read.csv(file.path(p,"summary.csv"));d$valid<-tolower(as.character(d$valid))=="true";out<-list()
for(i in seq_len(nrow(s))){z<-s[i,];a<-d[d$case==z$case&d$parameter==z$parameter,];g<-a[a$valid,];b<-g$estimate-g$truth
 err<-max(abs(c(mean(b)-z$bias,sd(b)/sqrt(length(b))-z$bias_mcse,mean(a$score)-z$score_mean,sd(a$score)/sqrt(nrow(a))-z$score_mcse)),na.rm=TRUE)
 out[[i]]<-data.frame(case=z$case,parameter=z$parameter,error=err,pass=err<1e-10&&nrow(g)==z$valid&&nrow(a)==z$total)
}
x<-do.call(rbind,out);write.csv(x,file.path(p,"summary_R_check.csv"),row.names=FALSE);stopifnot(all(x$pass))
# Paired contrasts are reconstructed by matching replication IDs, including invalid masks.
q<-read.csv(file.path(p,"paired.csv"));checks<-logical(nrow(q))
for(i in seq_len(nrow(q))){z<-q[i,];a<-d[d$n==600&d$reliability==z$reliability&d$parameter==z$parameter&d$lambda==0,];b<-d[d$n==600&d$reliability==z$reliability&d$parameter==z$parameter&d$lambda==z$lambda,];b<-b[match(a$rep,b$rep),];k<-a$valid&b$valid;v<-b$estimate[k]-a$estimate[k];checks[i]<-sum(k)==z$joint_valid&&abs(mean(v)-z$difference)<1e-10&&abs(sd(v)/sqrt(length(v))-z$mcse)<1e-10}
stopifnot(all(checks));cat(nrow(x),"summary rows and",length(checks),"paired contrasts passed\n")
