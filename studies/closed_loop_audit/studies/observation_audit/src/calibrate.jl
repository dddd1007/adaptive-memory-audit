include("Audit.jl")
using .Audit, TOML, Statistics
using .Audit.InformativeObservation
out=Dict{String,Any}()
for (ri,r) in enumerate(Audit.DESIGN["reliabilities"]),l in Audit.DESIGN["lambdas"]
 c=Audit.configuration(r);seed=Audit.DESIGN["calibration_seed"]+100*(ri-1);n=Audit.DESIGN["calibration_sequences"]
 rate(a)=mean(simulate(c,seed,l,a;nseq=n).observed)
 if l==0;a=log(.81/.19)
 else
  lo=-3.;hi=4.
  for b in 1:Audit.DESIGN["calibration_bisections"]
   m=(lo+hi)/2
   if rate(m)<.81;lo=m;else;hi=m;end
  end
  a=(lo+hi)/2
 end
 train=rate(a);hold=mean(simulate(c,Audit.DESIGN["holdout_seed"]+100*(ri-1),l,a;nseq=n).observed)
 @assert abs(hold-.81)<=Audit.DESIGN["holdout_tolerance"]
 k="r$(round(Int,r*100))_l$l";out[k]=Dict("alpha"=>a,"training_rate"=>train,"holdout_rate"=>hold,"n_sequences"=>n)
 println(k," alpha=",a," holdout=",hold);flush(stdout)
end
write_toml(joinpath(Audit.ROOT,"config/calibration.toml"),out)
