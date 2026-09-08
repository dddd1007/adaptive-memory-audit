args<-commandArgs(TRUE);p<-args[1];dest<-args[2];dir.create(dest,recursive=TRUE,showWarnings=FALSE)
s<-read.csv(file.path(p,"outputs/formal/summary.csv"));q<-read.csv(file.path(p,"outputs/formal/paired.csv"))
b<-s[s$lambda==0&s$reliability==.9&s$parameter==3,];b<-b[order(b$n),]
q<-q[q$parameter==3,]
colors<-c("#2B6C9C","#B7652C","#333333")
draw_effects<-function(){
 par(mfrow=c(1,2),mar=c(4.5,4.7,3,1),mgp=c(2.9,.7,0),las=1,cex=.96)
 limits<-range(c(0,b$bias+c(-1,1)[1]*1.96*b$bias_mcse,b$bias+1.96*b$bias_mcse));limits<-limits+c(-1,1)*diff(limits)*.15
 plot(log10(b$n),b$bias,type="n",xaxt="n",ylim=limits,xlab="Independent sequences",ylab="Previous-failure bias",main="A. Ignorable-observation baseline")
 axis(1,at=log10(b$n),labels=format(b$n,big.mark=",",trim=TRUE));abline(h=0,lty=3,col="gray55")
 arrows(log10(b$n),b$bias-1.96*b$bias_mcse,log10(b$n),b$bias+1.96*b$bias_mcse,angle=90,code=3,length=.045,col=colors[1])
 points(log10(b$n),b$bias,pch=19,col=colors[1]);lines(log10(b$n),b$bias,col=colors[1])
 limits<-range(c(0,q$difference-1.96*q$mcse,q$difference+1.96*q$mcse));limits<-limits+c(-1,1)*diff(limits)*.15
 plot(1:3,rep(0,3),type="n",xaxt="n",ylim=limits,xlab="Diagnostic reliability",ylab="Paired coefficient difference",main="B. Observation-selection contrasts")
 axis(1,at=1:3,labels=c(".90",".70",".50"));abline(h=0,lty=3,col="gray55")
 for(l in 1:2){z<-q[q$lambda==l,];z<-z[match(c(.9,.7,.5),z$reliability),];x<-1:3+c(-.04,.04)[l]
 arrows(x,z$difference-1.96*z$mcse,x,z$difference+1.96*z$mcse,angle=90,code=3,length=.04,col=colors[l]);lines(x,z$difference,col=colors[l],lty=l);points(x,z$difference,col=colors[l],pch=c(19,17)[l])}
 legend("topright",c("lambda = 1 minus 0","lambda = 2 minus 0"),col=colors[1:2],lty=1:2,pch=c(19,17),bty="n",cex=.65)
}
d<-do.call(rbind,lapply(c(600,2400,6000),function(n)read.csv(file.path(p,paste0("outputs/profile_n",n,".csv")))))
d$valid<-tolower(as.character(d$valid))=="true"
stopifnot(nrow(d)==99,length(unique(paste(d$n,d$replication)))==9,all(d$delta_nll[d$valid]>=-1e-7))
draw_profiles<-function(){
 par(mfrow=c(1,3),mar=c(4.3,4.2,3.2,.7),mgp=c(2.6,.7,0),las=1,cex=.9)
 for(n in c(600,2400,6000)){
  a<-d[d$n==n,];plot(c(-.3,.9),c(0,6),type="n",xlab="Previous-failure coefficient",ylab="Increase in negative log likelihood",main=paste("n =",format(n,big.mark=",",trim=TRUE)))
  abline(v=.35,lty=3,col="gray65")
  for(i in 1:3){z<-a[a$replication==c(1,50,100)[i],];z<-z[order(z$previous),];v<-ifelse(z$valid,pmax(z$delta_nll,0),NA)
   lines(z$previous,v,col=colors[i],lty=i);points(z$previous,v,col=colors[i],pch=c(16,17,15)[i],cex=.55)}
  mtext(paste(sum(!a$valid),"invalid grid points omitted"),side=3,line=.2,cex=.66)
  if(n==600)legend("topleft",paste("Replication",c(1,50,100)),col=colors,lty=1:3,bty="n",cex=.70)
 }
}
for(kind in c("effects","profiles")){
 file<-if(kind=="effects")"figure_observation_extension_20260908" else "figure_observation_profiles_20260908"
 fn<-if(kind=="effects")draw_effects else draw_profiles
 png(file.path(dest,paste0(file,".png")),width=2400,height=1100,res=300);fn();dev.off()
 pdf(file.path(dest,paste0(file,".pdf")),width=8,height=3.67,useDingbats=FALSE);fn();dev.off()
}
write.csv(d,file.path(p,"outputs/profiles_all.csv"),row.names=FALSE)
cat("Two numerical figures and 99 profile points verified.\n")
