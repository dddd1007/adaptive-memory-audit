include("../src/Audit.jl")
using .Audit, TOML, LinearAlgebra
using .Audit.InformativeObservation
function constrained(v,x0,d,c)
 q=gl(16);s=settings();free=[1,2,4];x=copy(x0);x[3]=v
 for it in 1:100
  f,g,H=objective(x,d,c,q);gg=g[free];hh=H[free,free]
  maximum(abs.(gg))<s["gradient_tolerance"]&&break
  shift=max(0.,1e-4-eigmin(Symmetric(hh)));step=-(hh+shift*I)\gg
  norm(step)>3&&(step*=3/norm(step));scale=1.;accepted=false
  for k in 1:35
   y=copy(x);y[free]+=scale*step
   if objective(y,d,c,q;derivatives=false)[1]<=f+1e-4*scale*dot(gg,step)
    x=y;accepted=true;break
   end
   nf,cg,_=objective(y,d,c,q)
   if nf<=f+64eps(abs(f)) && maximum(abs.(cg[free]))<.5maximum(abs.(gg))
    x=y;accepted=true;break
   end
   scale/=2
  end
  accepted||break
 end
 f,g,H=objective(x,d,c,q)
 (nll=f,theta=x,gradient=maximum(abs.(g[free])),valid=maximum(abs.(g[free]))<s["gradient_tolerance"]&&abs(x[4])<s["gamma_boundary"]&&maximum(abs.(x[1:3]))<s["parameter_boundary"])
end
Audit.checkfreeze();rows=NamedTuple[]
for n in (isempty(ARGS) ? Audit.DESIGN["baseline_sizes"] : [parse(Int,ARGS[1])]),rep in Audit.DESIGN["profile_replicates"]
 z=(n=n,r=.9,lambda=0);k=Audit.key(z);f=TOML.parsefile(joinpath(Audit.ROOT,"outputs/formal",k,"rep$(lpad(rep,4,'0')).toml"))
 c=Audit.configuration(.9);d=simulate(c,f["seed"],0.,f["alpha"];nseq=n)
 for v in sort(unique([Audit.DESIGN["profile_grid"];f["estimate"][3]]))
  fits=[constrained(v,x,d,c) for x in [f["theta"]]]
  append!(fits,[constrained(v,x,d,c) for x in settings()["starts"]])
  good=filter(x->x.valid,fits);b=isempty(good) ? fits[argmin([x.nll for x in fits])] : good[argmin([x.nll for x in good])]
  push!(rows,(n=n,replication=rep,previous=v,nll=b.nll,delta_nll=b.nll-f["nll"],valid=b.valid,gradient=b.gradient,delay=b.theta[1],state=b.theta[2],retention=logistic(b.theta[4])))
 end
 write_csv(joinpath(Audit.ROOT,"outputs/profile_n$(n).csv"),rows)
 println("profile n=",n," rep=",rep);flush(stdout)
end
