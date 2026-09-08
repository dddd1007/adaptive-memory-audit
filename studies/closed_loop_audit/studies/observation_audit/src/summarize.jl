include("Audit.jl")
using .Audit, Statistics, TOML
using .Audit.InformativeObservation
Audit.checkfreeze()
stage=isempty(ARGS) ? "formal" : ARGS[1]
reps=stage=="formal" ? (1:Audit.DESIGN["replications"]) : (1:1)
records=Dict();rows=NamedTuple[];summary=NamedTuple[];paired=NamedTuple[];contrasts=Dict()
mc(x)=length(x)>1 ? std(x)/sqrt(length(x)) : NaN
av(x)=isempty(x) ? NaN : mean(x)
for z in Audit.cases()
 fs=[]
 for rep in reps
  path=joinpath(Audit.ROOT,"outputs",stage,Audit.key(z),"rep"*lpad(rep,4,'0')*".toml")
  strip(read(path*".sha256",String))==filehash(path)||error("Checksum mismatch")
  f=TOML.parsefile(path);push!(fs,f);records[(z.n,z.r,z.lambda,rep)]=f
  for j in 1:4
   truth=[.25,-.55,.35,.75][j]
   push!(rows,(case=Audit.key(z),n=z.n,reliability=z.r,lambda=z.lambda,rep=rep,parameter=j,truth=truth,
    estimate=f["estimate"][j],se=f["se"][j],lower=f["lower"][j],upper=f["upper"][j],valid=f["valid"],status=f["status"],
    score=f["truth_score_per_sequence"][j],actual_clip=f["truth_clips"]["opportunity_rate"],fitted_clip=f["fitted_clips"]["opportunity_rate"],
    observed_rate=f["observed_rate"],gradient=f["gradient_max"],info_min=f["normalized_information_min_eigenvalue"]))
  end
 end
 good=filter(f->f["valid"],fs)
 for j in 1:4
  tr=[.25,-.55,.35,.75][j];es=[f["estimate"][j]-tr for f in good];scores=[f["truth_score_per_sequence"][j] for f in fs]
  cover=[f["lower"][j]<=tr<=f["upper"][j] for f in good]
  ce=length(good)>1 ? cor([f["estimate"][3] for f in good],[f["estimate"][2] for f in good]) : NaN
  cp=length(good)>1 ? cor([f["estimate"][3] for f in good],[f["estimate"][4] for f in good]) : NaN
  push!(summary,(case=Audit.key(z),n=z.n,reliability=z.r,lambda=z.lambda,parameter=j,total=length(fs),valid=length(good),
   failure_rate=1-length(good)/length(fs),bias=av(es),bias_mcse=mc(es),rmse=isempty(es) ? NaN : sqrt(mean(abs2,es)),
   coverage=av(cover),coverage_all=sum(cover)/length(fs),score_mean=av(scores),score_mcse=mc(scores),
   actual_clip=av([f["truth_clips"]["opportunity_rate"] for f in fs]),fitted_clip=av([f["fitted_clips"]["opportunity_rate"] for f in good]),
   correlation_previous_state=ce,correlation_previous_retention=cp,
   information_min=av([f["normalized_information_min_eigenvalue"] for f in good])))
 end
end
for r in Audit.DESIGN["reliabilities"],l in (1,2),j in 1:4
 ds=Float64[]
 for rep in reps
  a=records[(600,r,0,rep)];b=records[(600,r,l,rep)]
  a["valid"]&&b["valid"]&&push!(ds,b["estimate"][j]-a["estimate"][j])
 end
 contrasts[(r,l,j)]=(estimate=av(ds),mcse=mc(ds),n=length(ds))
 push!(paired,(reliability=r,lambda=l,parameter=j,total=length(reps),joint_valid=length(ds),difference=av(ds),mcse=mc(ds)))
end
interactions=NamedTuple[]
for r in (.7,.5),l in (1,2),j in 1:4
 a=contrasts[(.9,l,j)];b=contrasts[(r,l,j)]
 push!(interactions,(reliability=r,reference_reliability=.9,lambda=l,parameter=j,lower_joint_valid=b.n,reference_joint_valid=a.n,
  difference_of_differences=b.estimate-a.estimate,mcse=sqrt(a.mcse^2+b.mcse^2)))
end
out=joinpath(Audit.ROOT,"outputs",stage)
write_csv(joinpath(out,"replications.csv"),rows);write_csv(joinpath(out,"summary.csv"),summary)
write_csv(joinpath(out,"paired.csv"),paired);write_csv(joinpath(out,"interactions.csv"),interactions)
manifest=NamedTuple[]
for z in Audit.cases(),rep in (stage=="formal" ? Audit.DESIGN["validation_replicates"] : [1])
 f=records[(z.n,z.r,z.lambda,rep)];ds=joinpath("validation",stage,Audit.key(z),"rep"*lpad(rep,4,'0')*".csv")
 push!(manifest,merge((dataset=ds,case=Audit.key(z),rep=rep,n=z.n,reliability=z.r,lambda=z.lambda,valid=f["valid"],nll=f["nll"],truth_nll=f["truth_nll"]),
  (;(Symbol("theta$j")=>f["theta"][j] for j in 1:4)...), (;(Symbol("estimate$j")=>f["estimate"][j] for j in 1:4)...),
  (;(Symbol("se$j")=>f["se"][j] for j in 1:4)...), (;(Symbol("score$j")=>f["truth_score_per_sequence"][j] for j in 1:4)...),
  (node_estimate_difference=f["node_check_estimate_difference"],node_nll_difference=f["node_check_nll_difference"],node_valid=f["node_check_valid"],clip_node_difference=f["clip_node_difference"])))
end
write_csv(joinpath(out,"validation_manifest.csv"),manifest)
println("Summarized ",length(records)," fits, retaining all denominators.")
