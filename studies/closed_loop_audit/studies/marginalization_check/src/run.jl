include("../../legacy_certification/src/Certified.jl")
using .Certified,LinearAlgebra,Statistics
const P=normpath(joinpath(@__DIR__,".."))
function gh(q)
 E=eigen(SymTridiagonal(zeros(q),sqrt.(collect(1:q-1))));(E.values,E.vectors[1,:].^2)
end
z,w=gh(40);rows=NamedTuple[]
for rep in 0:199
 d=Certified.simulate_spaced(20260903+100000+700*2000+rep,30,.7)
 for adjustment in ("recorded_belief","logged_plan")
  x=adjustment=="recorded_belief" ? d[:belief] : d[:plan]
  H=hcat(ones(length(x)),x,d[:previous]);m=d[:memory];mh=H*(H\m);res=m-mh;v=mean(abs2,res)
  eta=-2.4 .+.25*d[:actual] .-.55*mh .+.35*d[:previous]
  mu=zeros(length(x));der=zeros(length(x))
  for k in eachindex(z)
   p=Certified.sigmoid.(eta.-.55*sqrt(v)*z[k]);mu+=w[k]*p;der+=w[k]*p.*(1 .-p)
  end
  factor=der./(mu.*(1 .-mu))
  push!(rows,(replication=rep,adjustment=adjustment,residual_state_variance=v,logit_variance=.55^2*v,mean_local_factor=mean(factor),min_local_factor=minimum(factor),max_local_factor=maximum(factor)))
  if rep==0
   Certified.write_namedtuples(joinpath(P,"validation",adjustment*".csv"),[(eta=eta[i],residual=res[i],factor=factor[i]) for i in eachindex(x)])
  end
 end
end
Certified.write_namedtuples(joinpath(P,"outputs/replications.csv"),rows)
summary=NamedTuple[]
for a in ("recorded_belief","logged_plan")
 r=filter(x->x.adjustment==a,rows)
 push!(summary,(adjustment=a,replications=length(r),residual_state_variance=mean(x.residual_state_variance for x in r),logit_variance=mean(x.logit_variance for x in r),local_factor=mean(x.mean_local_factor for x in r),factor_mcse=std([x.mean_local_factor for x in r])/sqrt(length(r))))
end
Certified.write_namedtuples(joinpath(P,"outputs/summary.csv"),summary)
