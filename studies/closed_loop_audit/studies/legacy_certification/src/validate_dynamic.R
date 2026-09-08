p<-commandArgs(TRUE)[1];m<-read.csv(file.path(p,"validation/dynamic_manifest.csv"));out<-list()
for(file in unique(m$file)){
 z<-m[m$file==file,];d<-read.csv(file.path(p,"validation",file));n<-max(d$sequence);tt<-max(d$opportunity)
 mat<-function(k){a<-matrix(0,n,tt);a[cbind(d$sequence,d$opportunity)]<-d[[k]];a};y<-mat("y");a<-mat("action");b<-d$baseline[match(1:n,d$sequence)];arch<-z$architecture[1]
 fn<-function(x){state<-b;prev<-rep(0,n);v<-0;gain<-plogis(x[4])*(if(arch=="tutor") .8 else 1)
 for(t in 1:tt){eta<-if(arch=="tutor")x[1]+x[2]*state+x[3]*a[,t] else -2.4+x[1]*a[,t]+x[2]*state+x[3]*prev;eta<-pmin(pmax(eta,-30),30);prob<-plogis(eta);v<-v-sum(y[,t]*log(pmax(prob,1e-12))+(1-y[,t])*log(pmax(1-prob,1e-12)));state<-if(arch=="tutor")state+gain*(y[,t]-prob)+.04 else gain*state+.45*(1-y[,t])-.65*y[,t];state<-pmin(pmax(state,-4.5),4.5);prev<-y[,t]};v}
 tj<-as.numeric(z[1,paste0("theta",1:4)]);od<-abs(fn(tj)-z$nll[1]);x0<-if(arch=="tutor")c(.3,.95,-.95,qlogis(.3/.8)) else c(.2,-.5,.3,qlogis(.7))
 f<-optim(x0,fn,method="BFGS",control=list(reltol=1e-13,maxit=1000,ndeps=rep(1e-5,4)));H<-optimHess(f$par,fn,control=list(ndeps=rep(1e-4,4)));se<-sqrt(diag(solve(H)));scale<-if(arch=="tutor") .8 else 1;est<-c(f$par[1:3],scale*plogis(f$par[4]));se[4]<-se[4]*est[4]*(1-est[4]/scale)
 ed<-max(abs(est-z$estimate));sd<-max(abs(se-z$se));pass<-f$convergence==0&&od<1e-7&&ed<1e-4&&sd<1e-3
 out[[length(out)+1]]<-data.frame(file=file,objective_difference=od,estimate_difference=ed,se_difference=sd,pass=pass)
}
x<-do.call(rbind,out);write.csv(x,file.path(p,"validation/dynamic_R.csv"),row.names=FALSE);print(x);stopifnot(all(x$pass));writeLines(capture.output(sessionInfo()),file.path(p,"validation/dynamic_R_session.txt"))
