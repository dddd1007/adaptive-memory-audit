module Audit
include("../vendor/src/InformativeObservation.jl")
Base.include(InformativeObservation,joinpath(@__DIR__,"StableOptimizer.jl"))
using .InformativeObservation, LinearAlgebra, Statistics, Random, TOML, SHA, Dates, Printf
const ROOT=normpath(joinpath(@__DIR__,".."))
const DESIGN=TOML.parsefile(joinpath(ROOT,"config/design.toml"))
function configuration(r)
 c=InformativeObservation.config()
 r==0.9 && return c # Preserve the original baseline configuration bit for bit.
 c["population"]["baseline_reliability"]=r;c["population"]["baseline_error_variance"]=(1-r)/r
 c["estimation"]["posterior_mean_multiplier"]=r;c["estimation"]["posterior_variance"]=1-r
 c
end
truth(c)=[c["response"]["delay_coefficient"],c["response"]["state_coefficient"],c["response"]["previous_failure_coefficient"],log(c["learner"]["retention"]/(1-c["learner"]["retention"]))]
function actual_clips(d,c,seed)
 n,T=size(d.y);m=randn(Xoshiro(seed),n).*sqrt(c["population"]["initial_state_variance"])
 hits=0;anyhit=falses(n);r=c["learner"];lo,hi=r["state_clip"]
 for t in 1:T-1,i in 1:n
  inc=d.observed[i,t] ? (d.y[i,t]==0 ? r["success_increment"] : r["failure_increment"]) : 0.
  raw=r["retention"]*m[i]+inc;hit=raw<lo||raw>hi;hits+=hit;anyhit[i]|=hit;m[i]=clamp(raw,lo,hi)
 end
 (opportunity_rate=hits/(n*(T-1)),sequence_rate=mean(anyhit))
end
# Posterior probability of clipped paths under the fitted response-only model.
# Uses intervals through T-1, because no response uses the final state update.
function posterior_clips(theta,d,c;nodes=16)
 n,T=size(d.y);r=c["learner"];phi=logistic(theta[4]);q=gl(nodes);total=0.;ever=0.
 for i in 1:n
  iq=InformativeObservation.partition_rule(phi,d,c,q,i);ll=Float64[];counts=Int[]
  for k in eachindex(iq.nodes)
   m=c["estimation"]["posterior_mean_multiplier"]*d.z0[i]+sqrt(c["estimation"]["posterior_variance"])*iq.nodes[k]
   v=0.;l=log(iq.weights[k]);hits=0
   for t in 1:T
    if d.observed[i,t]
     eta=c["response"]["intercept"]+theta[1]*d.action[i,t]+theta[2]*m+theta[3]*v
     l+=InformativeObservation.logbern(d.y[i,t],eta);v=d.y[i,t]
     inc=v==0 ? r["success_increment"] : r["failure_increment"]
    else;inc=0.;end
    raw=phi*m+inc
    hits+=(t<T&&(raw<r["state_clip"][1]||raw>r["state_clip"][2]))
    m=clamp(raw,r["state_clip"]...)
   end
   push!(ll,l);push!(counts,hits)
  end
  w=exp.(ll.-maximum(ll));w/=sum(w);total+=dot(w,counts)/(T-1);ever+=sum(w[counts.>0])
 end
 (opportunity_rate=total/n,sequence_rate=ever/n)
end
function cases()
 v=[(n=600,r=r,lambda=l) for r in DESIGN["reliabilities"] for l in DESIGN["lambdas"]]
 append!(v,[(n=n,r=.9,lambda=0) for n in DESIGN["baseline_sizes"] if n!=600]);v
end
key(z)=@sprintf("n%d_r%d_l%d",z.n,round(Int,z.r*100),z.lambda)
function sourcehashes()
 files=String[]
 for folder in ("src","vendor","config"), (root,dirs,fs) in walkdir(joinpath(ROOT,folder)), f in fs
  f=="freeze.toml"&&continue
  push!(files,joinpath(root,f))
 end
 Dict(relpath(f,ROOT)=>filehash(f) for f in sort(files))
end
function checkfreeze()
 f=TOML.parsefile(joinpath(ROOT,"config/freeze.toml"));f["files"]==sourcehashes()||error("Scientific freeze mismatch");f
end
function onerun(z,rep,stage)
 c=configuration(z.r);s=settings();cal=TOML.parsefile(joinpath(ROOT,"config/calibration.toml"))
 k=@sprintf("r%d_l%d",round(Int,z.r*100),z.lambda);alpha=cal[k]["alpha"]
 ri=findfirst(==(z.r),DESIGN["reliabilities"])
 seed=DESIGN[stage=="formal" ? "formal_seed" : "smoke_seed"]+1000*(ri-1)+rep
 dest=joinpath(ROOT,"outputs",stage,key(z),@sprintf("rep%04d.toml",rep))
 if isfile(dest)
  checkfreeze();isfile(dest*".sha256")&&strip(read(dest*".sha256",String))==filehash(dest)||error("Result checksum mismatch")
  return
 end
 d=simulate(c,seed,z.lambda,alpha;nseq=z.n)
 f=fit(d,c,s);nll,g,H=objective(truth(c),d,c,gl(16))
 f["truth_score_per_sequence"]=-g/z.n;f["truth_nll"]=nll
 f["truth_clips"]=Dict(string(k)=>v for (k,v) in pairs(actual_clips(d,c,seed)))
 pc=posterior_clips(f["theta"],d,c);f["fitted_clips"]=Dict(string(k)=>v for (k,v) in pairs(pc))
 if f["valid"]
  h=exact_hessian(f["theta"],d,c,gl(16));co=inv(Symmetric(h));sc=sqrt.(diag(co));cr=co./(sc*sc')
  f["information_correlations"]=[cr[3,2],cr[3,4],cr[2,4]]
  a=sqrt.(diag(h));f["normalized_information_min_eigenvalue"]=eigmin(Symmetric(h./(a*a')))
 else
  f["information_correlations"]=fill(NaN,3);f["normalized_information_min_eigenvalue"]=NaN
 end
 f["n_sequences"]=z.n;f["reliability"]=z.r;f["lambda"]=z.lambda;f["replication"]=rep;f["seed"]=seed;f["alpha"]=alpha
 if stage!="formal"||rep in DESIGN["validation_replicates"]
  file=joinpath(ROOT,"validation",stage,key(z),@sprintf("rep%04d.csv",rep));write_dataset(file,d)
  hi=fit(d,c,s;nodes=32);f["node_check_estimate_difference"]=maximum(abs.(hi["estimate"]-f["estimate"]))
  f["node_check_nll_difference"]=abs(hi["nll"]-f["nll"]);f["node_check_valid"]=hi["valid"]
  p32=posterior_clips(f["theta"],d,c;nodes=32);f["clip_node_difference"]=abs(p32.opportunity_rate-pc.opportunity_rate)
  write_toml(joinpath(dirname(file),"design.toml"),c)
 end
 write_toml(dest,f);write(dest*".sha256",filehash(dest)*"\n")
 println(key(z)," rep=",rep," valid=",f["valid"]," sec=",round(f["elapsed_seconds"],digits=2));flush(stdout)
end
end
