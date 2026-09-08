# Independent likelihood, finite-difference scores and refits in base R.
args <- commandArgs(TRUE); study <- normalizePath(args[1]); stage <- args[2]
manifest <- read.csv(file.path(study,"outputs",stage,"validation_manifest.csv"))
manifest <- manifest[manifest$rep==1,]
manifest$valid <- tolower(as.character(manifest$valid))=="true"
output <- file.path(study,"validation",paste0(stage,"_independent_R.csv"))
numeric_toml <- function(path) {
  ans <- list(); section <- ""
  for(line in readLines(path)) {
    line <- trimws(sub("#.*$","",line))
    if(grepl("^\\[.*\\]$",line)) section <- sub("^\\[(.*)\\]$","\\1",line)
    if(grepl("^[A-Za-z_]+ *= *[-+0-9.eE]+$",line)) {
      part <- strsplit(line,"=",fixed=TRUE)[[1]]
      key <- paste(c(if(nzchar(section)) section,trimws(part[1])),collapse=".")
      ans[[key]] <- as.numeric(trimws(part[2]))
    }
  }
  ans
}


gh <- function(q) {
  J <- matrix(0,q,q); J[cbind(1:(q-1),2:q)] <- sqrt(1:(q-1)); J <- J+t(J)
  e <- eigen(J,symmetric=TRUE); o <- order(e$values)
  list(nodes=e$values[o],weights=e$vectors[1,o]^2)
}
stopifnot(abs(sum(gh(21)$weights)-1)<1e-12,abs(sum(gh(21)$weights*gh(21)$nodes^2)-1)<1e-12)
read_data <- function(path) {
  d <- read.csv(path); n <- max(d$sequence); tt <- max(d$opportunity)
  mat <- function(col) { a<-matrix(NA_real_,n,tt); a[cbind(d$sequence,d$opportunity)]<-d[[col]];a }
  stopifnot(nrow(d)==n*tt,!anyDuplicated(d[c("sequence","opportunity")]))
  list(z0=d$z0[match(1:n,d$sequence)],a=mat("action"),r=mat("observed"),y=mat("y"),lambda=d$lambda[1],alpha=d$alpha[1])
}
softplus <- function(x) pmax(x,0)+log1p(exp(-abs(x)))
nll <- function(theta,d,q,aware=FALSE) {
  n <- length(d$z0); nq <- length(q$nodes)
  m <- outer(c[["estimation.posterior_mean_multiplier"]]*d$z0,rep(1,nq)) +
       outer(rep(1,n),sqrt(c[["estimation.posterior_variance"]])*q$nodes)
  ll <- matrix(rep(log(q$weights),each=n),n,nq); previous <- rep(0,n)
  phi <- plogis(theta[4])
  for(t in seq_len(ncol(d$a))) {
    rr <- d$r[,t]; yy <- ifelse(rr==1,d$y[,t],0)
    if(aware) {
      eta_r <- d$alpha+d$lambda*m
      ll <- ll+rr*eta_r-softplus(eta_r)
    }
    eta <- c[["response.intercept"]]+theta[1]*d$a[,t]+theta[2]*m+theta[3]*previous
    ll <- ll+rr*(yy*eta-softplus(eta))
    increment <- ifelse(rr==1,ifelse(yy==0,c[["learner.success_increment"]],c[["learner.failure_increment"]]),0)
    m <- pmin(pmax(phi*m+increment,-4.5),4.5)
    previous <- ifelse(rr==1,yy,previous)
  }
  mx <- apply(ll,1,max)
  -sum(mx+log(rowSums(exp(ll-mx))))
}
# Independent partitioned integration: construct breakpoints in each initial-state
# normal coordinate, then vectorize response paths across all quadrature points.
gl <- function(q) {
 J<-matrix(0,q,q);k<-1:(q-1);J[cbind(k,k+1)]<-k/sqrt(4*k*k-1);J<-J+t(J)
 e<-eigen(J,symmetric=TRUE);o<-order(e$values)
 list(nodes=e$values[o],weights=2*e$vectors[1,o]^2)
}
partition_all <- function(phi,d,q) {
 n<-length(d$z0);out<-vector("list",n)
 for(i in seq_len(n)) {
  a<-sqrt(c[["estimation.posterior_variance"]]);b<-c[["estimation.posterior_mean_multiplier"]]*d$z0[i]
  left<- -10;right<-10;cuts<-c(-10,-6,-3,0,3,6,10)
  for(t in seq_len(ncol(d$a)-1)) {
   inc<-if(d$r[i,t]==0) 0 else if(d$y[i,t]==0) c[["learner.success_increment"]] else c[["learner.failure_increment"]]
   a<-phi*a;b<-phi*b+inc
   if(a>.Machine$double.eps && left<right) {
    low<-(-4.5-b)/a;high<-(4.5-b)/a
    if(left<low && low<right) cuts<-c(cuts,low)
    if(left<high && high<right) cuts<-c(cuts,high)
    left<-max(left,low);right<-min(right,high)
   }
  }
  cuts<-sort(unique(cuts));half<-diff(cuts)/2;mid<-(head(cuts,-1)+tail(cuts,-1))/2
  z<-as.vector(outer(q$nodes,half)+rep(mid,each=length(q$nodes)))
  w<-rep(q$weights,length(half))*rep(half,each=length(q$nodes))*dnorm(z)
  out[[i]]<-list(m=c[["estimation.posterior_mean_multiplier"]]*d$z0[i]+sqrt(c[["estimation.posterior_variance"]])*z,w=w,id=rep(i,length(z)))
 }
 list(m=unlist(lapply(out,`[[`,"m")),w=unlist(lapply(out,`[[`,"w")),id=unlist(lapply(out,`[[`,"id")))
}
make_fn <- function(d,q,aware) {
 cache_phi<-NA_real_;cache<-NULL
 function(theta) {
  phi<-plogis(theta[4])
  if(is.na(cache_phi) || phi!=cache_phi) {cache<<-partition_all(phi,d,q);cache_phi<<-phi}
  id<-cache$id;m<-cache$m;ll<-log(cache$w);previous<-rep(0,length(d$z0))
  for(t in seq_len(ncol(d$a))) {
   rr<-d$r[id,t];yy<-ifelse(rr==1,d$y[id,t],0)
   if(aware) {eta_r<-d$alpha+d$lambda*m;ll<-ll+rr*eta_r-softplus(eta_r)}
   eta<-c[["response.intercept"]]+theta[1]*d$a[id,t]+theta[2]*m+theta[3]*previous[id]
   ll<-ll+rr*(yy*eta-softplus(eta))
   inc<-ifelse(rr==1,ifelse(yy==0,c[["learner.success_increment"]],c[["learner.failure_increment"]]),0)
   m<-pmin(pmax(phi*m+inc,-4.5),4.5)
   previous<-ifelse(d$r[,t]==1,d$y[,t],previous)
  }
  # Likelihoods for eight opportunities do not approach underflow in validation.
  -sum(log(rowsum(exp(ll),id,reorder=FALSE)[,1]))
 }
}

s <- numeric_toml(file.path(study,"vendor/config/execution.toml"))
rows <- list()
for(i in seq_len(nrow(manifest))) {
 z<-manifest[i,];c<-numeric_toml(file.path(study,dirname(z$dataset),"design.toml"));d<-read_data(file.path(study,z$dataset));fn<-make_fn(d,gl(16),FALSE)
 tj<-as.numeric(z[paste0("theta",1:4)]);truth<-c(.25,-.55,.35,qlogis(.75))
 od<-abs(fn(tj)-z$nll); td<-abs(fn(truth)-z$truth_nll)
 scores<-sapply(1:4,function(j){e<-rep(0,4);e[j]<-1e-5;-(fn(truth+e)-fn(truth-e))/2e-5/z$n})
 score_difference<-max(abs(scores-as.numeric(z[paste0("score",1:4)])))
 # R starts are fixed independently of Julia's final estimate.
 starts<-list(c(.1,-.4,.2,qlogis(.65)),c(.5,-.9,.6,qlogis(.85)))
 fits<-lapply(starts,function(x)optim(x,fn,method="BFGS",control=list(reltol=1e-12,maxit=500,ndeps=rep(1e-5,4))))
 best<-fits[[which.min(vapply(fits,`[[`,numeric(1),"value"))]];theta<-best$par
 H<-optimHess(theta,fn,control=list(ndeps=rep(1e-4,4)));ev<-eigen(H,symmetric=TRUE,only.values=TRUE)$values
 grad<-sapply(1:4,function(j){e<-rep(0,4);e[j]<-1e-5;(fn(theta+e)-fn(theta-e))/2e-5})
 valid<-best$convergence==0&&min(ev)>0&&kappa(H,exact=TRUE)<1e10&&max(abs(grad))<1e-3&&abs(theta[4])<9&&max(abs(theta[1:3]))<20
 est<-c(theta[1:3],plogis(theta[4]));se<-rep(NA_real_,4)
 if(valid){se<-sqrt(diag(solve(H)));se[4]<-se[4]*est[4]*(1-est[4])}
 for(j in 1:4){
  applicable<-valid&&z$valid;ed<-abs(est[j]-z[[paste0("estimate",j)]]);sd<-abs(se[j]-z[[paste0("se",j)]])
  fixed_pass<-od<1e-7&&td<1e-7&&score_difference<1e-7
  estimate_pass<-if(applicable)ed<=s$r_parameter_atol+s$r_parameter_rtol*abs(z[[paste0("estimate",j)]])&&sd<=s$r_se_atol+s$r_se_rtol*abs(z[[paste0("se",j)]]) else NA
  rows[[length(rows)+1]]<-data.frame(case=z$case,parameter=j,julia_valid=z$valid,r_valid=valid,objective_difference=od,truth_nll_difference=td,score_difference=score_difference,estimate_difference=ed,se_difference=sd,fixed_pass=fixed_pass,estimate_applicable=applicable,estimate_pass=estimate_pass)
 }
 write.csv(do.call(rbind,rows),output,row.names=FALSE)
 cat(z$case,"objective",od,"truth score",score_difference,"R valid",valid,"\n");flush.console()
}
a<-do.call(rbind,rows);writeLines(capture.output(sessionInfo()),paste0(output,".session.txt"))
stopifnot(all(a$fixed_pass),all(a$estimate_pass[a$estimate_applicable]))
