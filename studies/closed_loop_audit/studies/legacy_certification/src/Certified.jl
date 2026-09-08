module Certified
using LinearAlgebra,Statistics,TOML,SHA,Dates
const STUDY=normpath(joinpath(@__DIR__,".."))
# The unchanged source is evaluated with output directories redirected to this study.
source=read(joinpath(STUDY,"vendor/src/run_revision_simulations.jl"),String)
source=replace(source,"include(joinpath(@__DIR__, \"BRMCore.jl\"))"=>"include(\""*joinpath(STUDY,"vendor/src/BRMCore.jl")*"\")")
source=replace(source,"const ROOT = normpath(joinpath(@__DIR__, \"..\", \"..\"))"=>"const ROOT = \""*STUDY*"\"")
source=replace(source,"outputs_julia"=>"outputs")
include_string(@__MODULE__,source,joinpath(STUDY,"vendor/src/run_revision_simulations.jl"))
const AUDITS=NamedTuple[];const DFS=Float64[];const DYNAMIC=NamedTuple[]
# Keep the exact original IRLS calculation as a separately named implementation.
a=findfirst("function logistic_full",source).start;b=findnext("\"\"\"CR3",source,a).start
include_string(@__MODULE__,replace(source[a:b-1],"function logistic_full"=>"function original_logistic_full"))
function logistic_full(X::Matrix{Float64},y::Vector{Float64};max_iter=80)
 beta,prob,bread,ok,X1,w=original_logistic_full(X,y;max_iter)
 eta=X1*beta;rawp=sigmoid.(eta);raww=rawp.*(1 .-rawp);H=X1'*(raww.*X1)
 score=maximum(abs.(X1'*(y-rawp)));mineig=eigmin(Symmetric(H));cn=cond(H)
 floors=count(<(1e-7),raww);clips=count(x->abs(x)>35,eta)
 valid=ok&&score<1e-5&&mineig>0&&cn<1e10&&floors==0&&clips==0
 push!(AUDITS,(kind="logistic",n=length(y),p=length(beta),valid=valid,score=score,hessian_min=mineig,condition=cn,floors=floors,clips=clips))
 beta,prob,bread,valid,X1,w
end
function tcrit975(df::Real)
 push!(DFS,df)
 v=max(Float64(df),4.01);z=1.959963984540054
 z+(z^3+z)/(4v)+(5z^5+16z^3+3z)/(96v^2)+(3z^7+19z^5+17z^3-15z)/(384v^3)
end
# OLS has no optimizer: certify its normal equations and information matrix.
a=findfirst("function ols_cr2_satt",source).start;b=findnext("function simulate_spaced",source,a).start
s=replace(source[a:b-1],"function ols_cr2_satt"=>"function original_ols_cr2_satt")
include_string(@__MODULE__,s)
function ols_cr2_satt(X::Matrix{Float64},y::Vector{Float64},clusters::Vector{Int};focal=2)
 H=X'*X;beta=H\(X'*y);g=maximum(abs.(X'*(y-X*beta)));mineig=eigmin(Symmetric(H));cn=cond(H)
 f=original_ols_cr2_satt(X,y,clusters;focal)
 valid=g<1e-5&&mineig>0&&cn<1e10&&all(isfinite,f)&&f[2]>0&&f[3]>0
 push!(AUDITS,(kind="ols",n=length(y),p=length(beta),valid=valid,score=g,hessian_min=mineig,condition=cn,floors=0,clips=0))
 valid||error("OLS certification failed; retain diagnostics and investigate")
 f
end
ng(f,x;h=1e-5)=[(f(x+[i==j ? h : 0. for i in 1:4])-f(x-[i==j ? h : 0. for i in 1:4]))/(2h) for j in 1:4]
function refine(f,x0)
 x,_=nelder_mead(f,x0;maxiter=500,tol=1e-9)
 for it in 1:50
  g=ng(f,x);maximum(abs.(g))<1e-5&&break
  H=numeric_hessian(f,x);shift=max(0.,1e-4-eigmin(Symmetric(H)));step=-(H+shift*I)\g
  norm(step)>2&&(step*=2/norm(step));a=1.;val=f(x);accepted=false
  for k in 1:35
   y=x+a*step
   if f(y)<=val+1e-4*a*dot(g,step);x=y;accepted=true;break;end
   a/=2
  end
  accepted||break
 end
 x,f(x),maximum(abs.(ng(f,x)))
end
function certified_dynamic(seed,a,arch;context_strength=0.,observation_strength=0.)
 if arch=="spaced"
  meta=simulate_spaced_dynamic(seed,a,n_people=30,n_items=20,n_opps=8;context_strength,observation_strength)
  f=x->spaced_dynamic_nll(x,meta.z0,meta.ymat,meta.amat,meta.observed)
  starts=[[.2,-.5,.3,log(.7/.3)],[.4,-.7,.6,log(.8/.2)],[0.,-.2,0.,log(.4/.6)]]
  truths=[.25,-.55,.35,.75];labels=["delay_slope","state_slope","previous_failure","retention"];scale=1.;rate=meta.observed_rate
 else
  data,meta=simulate_tutor(seed,a,n_people=30,n_skills=6,n_opps=8,calibrated_initial=true)
  f=x->dynamic_nll(x,meta.baseline,meta.ymat,meta.dmat)
  starts=[[.3,.95,-.95,log(.3/.5)],[.6,1.3,-1.3,log(.6/.4)],[0.,.5,-.5,log(.2/.8)]]
  truths=[.35,1.,-1.,.3];labels=["intercept","state_slope","difficulty_slope","update_gain"];scale=.8;rate=1.
 end
 fits=[refine(f,x) for x in starts];mn=minimum(z[2] for z in fits);eligible=filter(z->z[2]<=mn+1e-8&&z[3]<1e-5,fits)
 x,val,grad=isempty(eligible) ? fits[argmin([z[2] for z in fits])] : eligible[argmin([z[3] for z in eligible])]
 H=numeric_hessian(f,x;h=2e-4);H2=numeric_hessian(f,x;h=1e-4);ev=eigmin(Symmetric(H));cn=cond(H)
 boundary=abs(x[4])>=9||maximum(abs.(x[1:3]))>=20
 valid=grad<1e-5&&ev>0&&cn<1e10&&!boundary
 est=[x[1:3];scale*sigmoid(x[4])];se=fill(NaN,4);hs=NaN
 if valid
  se=sqrt.(diag(inv(Symmetric(H))));se2=sqrt.(diag(inv(Symmetric(H2))));hs=maximum(abs.(se-se2)./(1e-4 .+.005*se))
  valid=hs<=1;se[4]*=est[4]*(1-est[4]/scale)
 end
 push!(DYNAMIC,(architecture=arch,adaptivity=a,seed=seed,context=context_strength,observation=observation_strength,valid=valid,nll=val,gradient=grad,hessian_min=ev,condition=cn,boundary=boundary,hessian_check_ratio=hs,theta1=x[1],theta2=x[2],theta3=x[3],theta4=x[4]))
 [(parameter=labels[i],truth=truths[i],estimate=est[i],se=valid ? se[i] : NaN,covered=valid&&(est[i]-1.96se[i]<=truths[i]<=est[i]+1.96se[i]),observed_rate=rate) for i in 1:4]
end
tutor_dynamic_parameter_recovery(seed,a)=certified_dynamic(seed,a,"tutor")
spaced_dynamic_parameter_recovery(seed,a;context_strength=0.,observation_strength=0.)=certified_dynamic(seed,a,"spaced";context_strength,observation_strength)
function save_checks(name)
 isempty(AUDITS)||write_namedtuples(joinpath(STUDY,"validation",name*"_fits.csv"),AUDITS)
 isempty(DFS)||write_namedtuples(joinpath(STUDY,"validation",name*"_df.csv"),[(df=x,) for x in DFS])
 isempty(DYNAMIC)||write_namedtuples(joinpath(STUDY,"validation",name*"_dynamic.csv"),DYNAMIC)
end
end
