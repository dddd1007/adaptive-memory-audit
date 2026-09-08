args<-commandArgs(TRUE);p<-args[1]
s<-readLines(file.path(p,"src/independent_R.R"));a<-grep('^numeric_toml <-',s);b<-grep('^s <- numeric_toml',s);eval(parse(text=s[a:(b-1)]))
m<-read.csv(file.path(p,"outputs/formal/validation_manifest.csv"));out<-list()
for(i in seq_len(nrow(m))){z<-m[i,];c<-numeric_toml(file.path(p,dirname(z$dataset),"design.toml"));d<-read_data(file.path(p,z$dataset));fn<-make_fn(d,gl(16),FALSE);theta<-as.numeric(z[paste0("theta",1:4)]);truth<-c(.25,-.55,.35,qlogis(.75));err<-max(abs(fn(theta)-z$nll),abs(fn(truth)-z$truth_nll));out[[i]]<-data.frame(case=z$case,rep=z$rep,error=err,pass=err<1e-7)}
x<-do.call(rbind,out);write.csv(x,file.path(p,"validation/portable_fixed_R.csv"),row.names=FALSE);stopifnot(all(x$pass));cat(nrow(x),"independent fixed likelihood checks PASS\n")
