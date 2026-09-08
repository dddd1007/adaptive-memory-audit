p<-commandArgs(TRUE)[1];q<-40;J<-matrix(0,q,q);J[cbind(1:39,2:40)]<-sqrt(1:39);J<-J+t(J);e<-eigen(J,symmetric=TRUE);w<-e$vectors[1,]^2;out<-list()
for(a in c("recorded_belief","logged_plan")){d<-read.csv(file.path(p,"validation",paste0(a,".csv")));v<-mean(d$residual^2);pr<-plogis(outer(d$eta,-.55*sqrt(v)*e$values,"+"));mu<-drop(pr%*%w);der<-drop((pr*(1-pr))%*%w);err<-max(abs(der/(mu*(1-mu))-d$factor));out[[a]]<-data.frame(adjustment=a,error=err,pass=err<1e-12)}
x<-do.call(rbind,out);write.csv(x,file.path(p,"validation/R_check.csv"),row.names=FALSE);stopifnot(all(x$pass));print(x)
