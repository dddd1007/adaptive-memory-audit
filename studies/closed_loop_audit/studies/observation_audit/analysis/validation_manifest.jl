include("../src/Audit.jl");using .Audit,TOML
using .Audit.InformativeObservation
Audit.checkfreeze();rows=NamedTuple[]
for z in Audit.cases(),rep in [1]
 f=TOML.parsefile(joinpath(Audit.ROOT,"outputs/formal",Audit.key(z),"rep0001.toml"))
 ds=joinpath("validation/formal",Audit.key(z),"rep0001.csv")
 push!(rows,merge((dataset=ds,case=Audit.key(z),rep=rep,n=z.n,reliability=z.r,lambda=z.lambda,valid=f["valid"],nll=f["nll"],truth_nll=f["truth_nll"]),
 (;(Symbol("theta$j")=>f["theta"][j] for j in 1:4)...),(;(Symbol("estimate$j")=>f["estimate"][j] for j in 1:4)...),
 (;(Symbol("se$j")=>f["se"][j] for j in 1:4)...),(;(Symbol("score$j")=>f["truth_score_per_sequence"][j] for j in 1:4)...)))
end
write_csv(joinpath(Audit.ROOT,"outputs/formal/validation_manifest.csv"),rows)
