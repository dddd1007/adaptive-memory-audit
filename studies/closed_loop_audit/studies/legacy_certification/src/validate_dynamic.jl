include("Certified.jl")
using .Certified
rows=NamedTuple[]
for arch in ("spaced","tutor"),a in (0.,.7)
 seed=20260903+9000000+(arch=="spaced" ? 0 : 2000000)+Int(1000a)*1000
 fit=Certified.certified_dynamic(seed,a,arch);d=Certified.DYNAMIC[end]
 if arch=="spaced"
  m=Certified.simulate_spaced_dynamic(seed,a,n_people=30,n_items=20,n_opps=8)
  data=[(sequence=i,opportunity=t,baseline=m.z0[i],y=m.ymat[i,t],action=m.amat[i,t],observed=m.observed[i,t]) for t in axes(m.ymat,2) for i in axes(m.ymat,1)]
 else
  _,m=Certified.simulate_tutor(seed,a,n_people=30,n_skills=6,n_opps=8,calibrated_initial=true)
  data=[(sequence=i,opportunity=t,baseline=m.baseline[i],y=m.ymat[i,t],action=m.dmat[i,t],observed=true) for t in axes(m.ymat,2) for i in axes(m.ymat,1)]
 end
 file="$(arch)_a$(Int(100a)).csv";Certified.write_namedtuples(joinpath(Certified.STUDY,"validation",file),data)
 for j in 1:4;push!(rows,merge((file=file,architecture=arch,adaptivity=a,parameter=j,nll=d.nll,theta1=d.theta1,theta2=d.theta2,theta3=d.theta3,theta4=d.theta4),fit[j]));end
end
Certified.write_namedtuples(joinpath(Certified.STUDY,"validation/dynamic_manifest.csv"),rows)
