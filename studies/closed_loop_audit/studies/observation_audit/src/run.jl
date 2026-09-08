include("Audit.jl")
using .Audit
stage=ARGS[1];shard=parse(Int,ARGS[2]);nworkers=parse(Int,ARGS[3])
stage=="formal"&&Audit.checkfreeze()
reps=stage=="formal" ? (1:Audit.DESIGN["replications"]) : (1:1)
jobs=[(z,rep) for rep in reps for z in Audit.cases()]
for (i,(z,rep)) in enumerate(jobs)
 mod(i-1,nworkers)+1==shard||continue
 Audit.onerun(z,rep,stage)
end
