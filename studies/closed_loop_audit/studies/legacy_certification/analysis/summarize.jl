using Statistics
include("../src/Certified.jl")
using .Certified
function csvread(path)
 lines=readlines(path);cols=split(lines[1],',');[Dict(cols.=>split(l,',')) for l in lines[2:end] if !isempty(l)]
end
num(r,k)=isempty(r[k]) ? NaN : parse(Float64,r[k]);yes(r,k)=r[k] in ("true","1","1.0")
for name in readdir(joinpath(Certified.STUDY,"outputs"))
 endswith(name,".csv")||continue;occursin("summary",name)&&continue
 rs=csvread(joinpath(Certified.STUDY,"outputs",name));isempty(rs)&&continue
 groups=[k for k in ("architecture","adaptivity","n_people","context_strength","proxy_r2","estimator","parameter","mechanism","observation_strength") if haskey(rs[1],k)]
 buckets=Dict{Tuple,Vector}()
 for r in rs;push!(get!(buckets,Tuple(r[k] for k in groups),[]),r);end
 rows=NamedTuple[]
 for key in sort(collect(keys(buckets)))
  allr=buckets[key];good=filter(r->(!haskey(r,"converged")||yes(r,"converged"))&&isfinite(num(r,"se")),allr)
  e=[num(r,"estimate") for r in good];s=[num(r,"se") for r in good];tr=[haskey(r,"truth") ? num(r,"truth") : 0. for r in good];b=e-tr
  cov=[haskey(r,"covered") ? yes(r,"covered") : !yes(r,"rejected") for r in good]
  base=(; (Symbol(k)=>v for (k,v) in zip(groups,key))...)
  push!(rows,merge(base,(total=length(allr),valid=length(good),truth=mean(tr),estimate=mean(e),bias=mean(b),bias_mcse=std(b)/sqrt(length(b)),sd=std(e),se=mean(s),coverage=mean(cov),coverage_all=sum(cov)/length(allr),wrong_sign=mean(e.<0))))
 end
 Certified.write_namedtuples(joinpath(Certified.STUDY,"outputs",replace(name,".csv"=>"_summary.csv")),rows)
end
println("Certified Julia summaries written")
