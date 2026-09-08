include("../src/Audit.jl");using .Audit,TOML,LinearAlgebra
using .Audit.InformativeObservation
Audit.checkfreeze();rows=NamedTuple[];s=settings()
for z in Audit.cases(),rep in Audit.DESIGN["validation_replicates"]
 f=TOML.parsefile(joinpath(Audit.ROOT,"outputs/formal",Audit.key(z),"rep$(lpad(rep,4,'0')).toml"))
 c=Audit.configuration(z.r);d=read_dataset(joinpath(Audit.ROOT,"validation/formal",Audit.key(z),"rep$(lpad(rep,4,'0')).csv"));hi=fit(d,c,s;nodes=32)
 applicable=f["valid"]&&hi["valid"]
 er=maximum(abs.(f["estimate"]-hi["estimate"])./(s["quadrature_parameter_atol"] .+s["quadrature_parameter_rtol"]*abs.(f["estimate"])))
 sr=NaN;hr=NaN
 if applicable
  sr=maximum(abs.(f["se"]-hi["se"])./(s["quadrature_se_atol"] .+s["quadrature_se_rtol"]*abs.(f["se"])))
  h=exact_hessian(f["theta"],d,c,gl(16);step=5e-5);se=sqrt.(diag(inv(Symmetric(h))));se[4]*=f["estimate"][4]*(1-f["estimate"][4])
  hr=maximum(abs.(f["se"]-se)./(s["quadrature_se_atol"] .+s["quadrature_se_rtol"]*abs.(f["se"])))
 end
 pass=f["valid"]==hi["valid"]&&er<=1&&abs(f["nll"]-hi["nll"])<s["quadrature_nll_atol"]&&(!applicable||(sr<=1&&hr<=1))
 push!(rows,(case=Audit.key(z),replication=rep,valid16=f["valid"],valid32=hi["valid"],interval_applicable=applicable,parameter_tolerance_ratio=er,se_tolerance_ratio=sr,hessian_step_ratio=hr,nll_difference=abs(f["nll"]-hi["nll"]),pass=pass))
 write_csv(joinpath(Audit.ROOT,"validation/quadrature_checks.csv"),rows)
 println(Audit.key(z)," ",rep," pass=",pass);flush(stdout)
end
@assert all(x.pass for x in rows)
