args0 <- commandArgs(FALSE); script <- sub('^--file=', '', args0[grepl('^--file=',args0)])
root <- normalizePath(file.path(dirname(script),'..'))
smoke <- 'smoke' %in% commandArgs(TRUE)
mode <- if(smoke)'smoke' else 'formal'
expected_reps <- if(smoke)4 else 400
# Independent constants are checked against design.toml below; do not invoke Julia.
n <- 240L; TT <- 24L; train <- 12L
fixed_grid <- c(.10,.20,.30,.40,.50); uncertainty_grid <- c(.03,.08,.15,.25,.40)
truth <- function(f) if(f=='fixed') .30 else .15
cl <- function(x) pmax(-4.5,pmin(4.5,x))
path <- function(d, family, q, noisy=FALSE, wrong=FALSE) {
 x <- if(noisy) d$noisy else d$initial; v <- rep(.80,n)
 b0 <- if(wrong) .60 else .35; b1 <- if(wrong) .80 else 1
 loss <- brier <- stateerr <- proberr <- calib <- 0; tr <- 0
 for(t in seq_len(TT)) {
  p <- plogis(b0+b1*x-d$d[,t]); y <- d$y[,t]; pp <- pmax(1e-9,pmin(1-1e-9,p))
  ell <- -sum(y*log(pp)+(1-y)*log1p(-pp))
  if(t<=train) tr <- tr+ell else {
   loss<-loss+ell; brier<-brier+sum((y-p)^2); stateerr<-stateerr+sum((x-d$state[,t])^2)
   proberr<-proberr+sum((p-d$prob[,t])^2);calib<-calib+sum(p-y)
  }
  if(family=='fixed') gain<-q*d$m[t] else {
   prior <- v+q*d$m[t]; v<-1/(1/prior+pmax(p*(1-p),1e-5)); gain<-v
  }
  x <- cl(x+gain*(y-p)+.04)
 }
 c(train_nll=tr,test_logloss=loss/(n*12),brier=brier/(n*12),state_rmse=sqrt(stateerr/(n*12)),prob_rmse=sqrt(proberr/(n*12)),calibration_error=calib/(n*12))
}
checks<-list();check<-function(name,ok,error=NA_real_) {checks[[length(checks)+1L]]<<-data.frame(check=name,passed=isTRUE(ok),max_abs_error=error)}
config<-readLines(file.path(root,'config/design.toml'))
for(s in c('replications = 400','people = 30','skills = 8','opportunities = 24','training_opportunities = 12','fixed_truth = 0.30','uncertainty_truth = 0.15','baseline_error_sd = 0.20','response_intercept = 0.35','response_state_slope = 1.0','wrong_response_intercept = 0.60','wrong_response_state_slope = 0.80','practice_increment = 0.04','state_clip = 4.5','initial_variance = 0.80','block_length = 6'))check(paste('config',s),s %in% config)
files<-list.files(file.path(root,paste0('outputs/',mode)),pattern='[.]csv$',full.names=TRUE)
check('dataset_count',length(files)==8*expected_reps)
all<-do.call(rbind,lapply(files,read.csv,stringsAsFactors=FALSE))
check('analysis_row_count',nrow(all)==72*expected_reps)
check('unique_analysis_rows',!anyDuplicated(all[c('rep','family','environment','adaptivity','kind','spec')]))
counts<-aggregate(rep~family+environment+adaptivity+kind+spec,all,length)
check('all_cell_denominators',all(counts$rep==expected_reps))
check('validity_flags',all(all$valid %in% 0:1))
check('successful_outputs_finite',all(is.finite(as.matrix(all[all$valid==1,c('train_nll','test_logloss','brier','state_rmse','prob_rmse','calibration_error')]))))
check('oracle_state_exact',all(all$state_rmse[all$spec=='oracle']==0))
check('oracle_probability_exact',all(all$prob_rmse[all$spec=='oracle']==0))
fixed<-list.files(file.path(root,paste0('validation/',if(smoke)'smoke' else 'frozen')),pattern='_data[.]csv$',full.names=TRUE)
check('preselected_validation_datasets',length(fixed)==if(smoke)8 else 16)
for(file in fixed) {
 id<-sub('_data.csv','',basename(file),fixed=TRUE);cells<-strsplit(id,'_')[[1]]
 f<-cells[1];e<-cells[2];a<-if(cells[3]=='a0') 0 else .7;rep<-as.integer(sub('r','',cells[4]))
 z<-read.csv(file); check(paste(id,'rows_order'),nrow(z)==5760 && all(z$pair==rep(seq_len(n),TT)))
 mat<-function(key)matrix(z[[key]],nrow=n)
 d<-list(initial=z$initial[1:n],noisy=z$noisy[1:n],m=z$multiplier[seq(1,nrow(z),n)],y=mat('response'),d=mat('difficulty'),state=mat('state'),prob=mat('probability'))
 check(paste(id,'schedule'),identical(as.numeric(d$m),if(e=='constant')rep(1,24) else rep(rep(c(.5,1.5),each=6),2)))
 # Check generating state, probability, and recorded policy-belief recursion independently.
 x<-d$initial;v<-rep(.8,n);b<-z$belief[1:n];maxerr<-0
 for(t in 1:24) {
  p<-plogis(.35+x-d$d[,t]);maxerr<-max(maxerr,abs(x-d$state[,t]),abs(p-d$prob[,t]),abs(b-mat('belief')[,t]))
  if(f=='fixed') gain<-truth(f)*d$m[t] else {v<-1/(1/(v+truth(f)*d$m[t])+pmax(p*(1-p),1e-5));gain<-v}
  x<-cl(x+gain*(d$y[,t]-p)+.04);b<-cl(b+.25*(d$y[,t]-plogis(.35+b-d$d[,t]))+.04)
 }
 check(paste(id,'independent_recursions'),maxerr<1e-10,maxerr)
 julia<-all[all$rep==rep & all$family==f & all$environment==e & all$adaptivity==a,]
 jgrid<-read.csv(sub('_data.csv','_grid.csv',file,fixed=TRUE))
 for(noisy in c(FALSE,TRUE))for(wrong in c(FALSE,TRUE)) {
  pars<-c(fixed_grid,uncertainty_grid);families<-rep(c('fixed','uncertainty'),each=5)
  fits<-sapply(seq_along(pars),function(i)path(d,families[i],pars[i],noisy,wrong))
  gg<-jgrid[jgrid$noisy==as.integer(noisy)&jgrid$wrong==as.integer(wrong),]
  err<-max(abs(fits['train_nll',]-gg$train_nll));check(paste(id,noisy,wrong,'all_grid_objectives'),err<1e-8,err)
  best<-which.min(fits['train_nll',]);spec<-paste(if(noisy)'noisy' else 'exact',if(wrong)'wrong_response' else 'correct_response',sep='_')
  row<-julia[julia$kind=='selection' & julia$spec==spec,]
  check(paste(id,spec,'selection'),row$selected==families[best] && row$parameter==pars[best])
  err<-max(abs(fits[,best]-unlist(row[names(fits[,best])])));check(paste(id,spec,'metrics'),err<1e-8,err)
 }
 for(spec in c('oracle','initial_only','parameter_only','both','wrong_family')) {
  ff<-if(spec=='wrong_family')if(f=='fixed')'uncertainty' else 'fixed' else f
  q<-truth(ff)*if(spec %in% c('parameter_only','both'))1.5 else 1
  met<-path(d,ff,q,spec %in% c('initial_only','both'));row<-julia[julia$kind=='diagnostic' & julia$spec==spec,]
  err<-max(abs(met-unlist(row[names(met)])));check(paste(id,spec,'diagnostics'),err<1e-8,err)
 }
}
write.csv(do.call(rbind,checks),file.path(root,paste0('validation/',mode,'_independent_R_checks.csv')),row.names=FALSE)
write.csv(all,file.path(root,if(smoke)'outputs/smoke_combined.csv' else 'outputs/all_replications.csv'),row.names=FALSE,na='NaN')
write.csv(counts,file.path(root,paste0('validation/',mode,'_cell_denominators.csv')),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,'logs/R_sessionInfo.txt'))
cat('checks=',length(checks),' passed=',sum(vapply(checks,function(x)x$passed,logical(1))),'\n')
if(!all(vapply(checks,function(x)x$passed,logical(1))))stop('Independent validation failed')
