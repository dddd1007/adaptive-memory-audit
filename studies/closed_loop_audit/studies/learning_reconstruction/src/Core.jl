module Reconstruction
using Random, Statistics, TOML, SHA, Printf
const ROOT=dirname(@__DIR__)
const C=TOML.parsefile(joinpath(ROOT,"config/design.toml"))
sigmoid(x)=1/(1+exp(-x))
clipstate(x)=clamp(x,-C["state_clip"],C["state_clip"])
parameter(f)=C[f=="fixed" ? "fixed_truth" : "uncertainty_truth"]
function multipliers(environment)
    [environment=="constant" ? 1.0 : C["changing_multipliers"][mod(div(t-1,C["block_length"]),2)+1] for t in 1:C["opportunities"]]
end
function update(x,v,p,y,f,q,m)
    if f=="fixed"
        gain=q*m
    else
        pred=v+q*m
        v=1/(1/pred+max(p*(1-p),C["information_floor"]))
        gain=v
    end
    clipstate(x+gain*(y-p)+C["practice_increment"]),v
end
function generate(rep,family,environment,a; smoke=false)
    rng=Xoshiro(C[smoke ? "smoke_seed" : "master_seed"]+rep)
    np=C["people"]; ns=C["skills"]; n=np*ns; T=C["opportunities"]
    ability=.80randn(rng,np); difficulty=.45randn(rng,ns)
    initial=[.15+ability[div(i-1,ns)+1]-difficulty[mod(i-1,ns)+1]+.25randn(rng) for i in 1:n]
    noisy=initial+C["baseline_error_sd"]*randn(rng,n)
    belief=initial+C["baseline_error_sd"]*randn(rng,n)
    plan_noise=.10randn(rng,n,T); enact_noise=.25randn(rng,n,T); u=rand(rng,n,T)
    state=copy(initial); variance=fill(C["initial_variance"],n); m=multipliers(environment)
    states=zeros(n,T); probs=zeros(n,T); y=zeros(n,T); d=zeros(n,T); beliefs=zeros(n,T)
    @inbounds for t in 1:T, i in 1:n
        states[i,t]=state[i];beliefs[i,t]=belief[i]
        plan=clamp(a*belief[i]-.35+plan_noise[i,t],-2.25,2.25)
        d[i,t]=round(clamp(plan+enact_noise[i,t],-2.25,2.25)/.25)*.25
        p=sigmoid(.35+state[i]-d[i,t]);probs[i,t]=p;y[i,t]=u[i,t]<p
        state[i],variance[i]=update(state[i],variance[i],p,y[i,t],family,parameter(family),m[t])
        bp=sigmoid(.35+belief[i]-d[i,t])
        belief[i]=clipstate(belief[i]+.25*(y[i,t]-bp)+C["practice_increment"])
    end
    (;rep,family,environment,a,initial,noisy,m,states,probs,y,d,beliefs)
end
function path(data,f,q; noisy=false,wrong=false,train_only=false)
    state=copy(noisy ? data.noisy : data.initial);variance=fill(C["initial_variance"],length(state))
    b0=C[wrong ? "wrong_response_intercept" : "response_intercept"]
    b1=C[wrong ? "wrong_response_state_slope" : "response_state_slope"]
    train=0.0; loss=0.0;brier=0.0;se=0.0;pe=0.0;ce=0.0;n=length(state)
    cutoff=C["training_opportunities"]; T=train_only ? cutoff : size(data.y,2)
    @inbounds for t in 1:T, i in 1:n
        p=sigmoid(b0+b1*state[i]-data.d[i,t]); y=data.y[i,t]
        pp=clamp(p,C["probability_floor"],1-C["probability_floor"])
        ell=-y*log(pp)-(1-y)*log1p(-pp)
        if t<=cutoff
            train+=ell
        else
            loss+=ell;brier+=(y-p)^2;se+=(state[i]-data.states[i,t])^2
            pe+=(p-data.probs[i,t])^2;ce+=p-y
        end
        state[i],variance[i]=update(state[i],variance[i],p,y,f,q,data.m[t])
    end
    den=n*(size(data.y,2)-cutoff)
    (;train_nll=train,test_logloss=loss/den,brier=brier/den,state_rmse=sqrt(se/den),prob_rmse=sqrt(pe/den),calibration_error=ce/den)
end
function grid_fit(data; noisy=false,wrong=false)
    candidates=NamedTuple[]
    for f in C["families"], q in C[f=="fixed" ? "fixed_grid" : "uncertainty_grid"]
        push!(candidates,(family=f,parameter=q,train_nll=path(data,f,q;noisy,wrong,train_only=true).train_nll))
    end
    all(isfinite(x.train_nll) for x in candidates)||error("nonfinite_grid")
    order=sortperm([x.train_nll for x in candidates]); best=candidates[first(order)]
    best_fixed=minimum(x.train_nll for x in candidates if x.family=="fixed")
    best_uncertainty=minimum(x.train_nll for x in candidates if x.family=="uncertainty")
    near=abs(best_fixed-best_uncertainty)<=C["near_tie_tolerance"]
    grid=C[best.family=="fixed" ? "fixed_grid" : "uncertainty_grid"]
    met=path(data,best.family,best.parameter;noisy,wrong)
    (;selected=best.family,parameter=best.parameter,correct=Float64(best.family==data.family),near_tie=Float64(near),boundary=Float64(best.parameter in (first(grid),last(grid))),parameter_abs_error=best.family==data.family ? abs(best.parameter-parameter(data.family)) : NaN,met...),candidates
end
function base_row(data,kind,spec)
    (;rep=data.rep,family=data.family,environment=data.environment,adaptivity=data.a,kind,spec)
end
function analyze(data)
    rows=NamedTuple[]
    for noisy in (false,true),wrong in (false,true)
        spec=(noisy ? "noisy" : "exact")*"_"*(wrong ? "wrong_response" : "correct_response")
        try
            fit,_=grid_fit(data;noisy,wrong)
            vals=(fit.train_nll,fit.test_logloss,fit.brier,fit.state_rmse,fit.prob_rmse,fit.calibration_error)
            all(isfinite,vals)||error("nonfinite_metric")
            push!(rows,(;base_row(data,"selection",spec)...,valid=1,fit...,error="none"))
        catch err
            push!(rows,(;base_row(data,"selection",spec)...,valid=0,selected="invalid",parameter=NaN,correct=NaN,near_tie=NaN,boundary=NaN,parameter_abs_error=NaN,train_nll=NaN,test_logloss=NaN,brier=NaN,state_rmse=NaN,prob_rmse=NaN,calibration_error=NaN,error=string(typeof(err))))
        end
    end
    for spec in ("oracle","initial_only","parameter_only","both","wrong_family")
        f=spec=="wrong_family" ? (data.family=="fixed" ? "uncertainty" : "fixed") : data.family
        q=parameter(f)*(spec in ("parameter_only","both") ? C["parameter_error_multiplier"] : 1.0)
        met=path(data,f,q;noisy=spec in ("initial_only","both"))
        valid=all(isfinite,values(met))
        push!(rows,(;base_row(data,"diagnostic",spec)...,valid=Int(valid),selected=f,parameter=q,correct=NaN,near_tie=NaN,boundary=NaN,parameter_abs_error=NaN,met...,error=valid ? "none" : "nonfinite_metric"))
    end
    rows
end
function writecsv(file,rows)
    mkpath(dirname(file)); tmp=file*".tmp"
    open(tmp,"w") do io
        println(io,join(string.(keys(first(rows))),","))
        for row in rows;println(io,join(string.(values(row)),","));end
    end
    mv(tmp,file;force=true)
end
cellname(f,e,a)=f*"_"*e*"_a"*(a==0 ? "0" : "7")
function exportdata(data,base)
    n,T=size(data.y)
    rows=[(;pair=i,opportunity=t,initial=data.initial[i],noisy=data.noisy[i],multiplier=data.m[t],state=data.states[i,t],probability=data.probs[i,t],belief=data.beliefs[i,t],difficulty=data.d[i,t],response=data.y[i,t]) for t in 1:T for i in 1:n]
    writecsv(base*"_data.csv",rows)
    grids=NamedTuple[]
    for noisy in (false,true),wrong in (false,true)
        _,g=grid_fit(data;noisy,wrong)
        for row in g;push!(grids,(;noisy=Int(noisy),wrong=Int(wrong),row...));end
    end
    writecsv(base*"_grid.csv",grids)
end
function sourcehashes()
    files=["config/design.toml","README.md","src/Core.jl","src/run.jl","src/test.jl","src/validate.R","src/report.R","src/summarize.jl"]
    Dict(f=>bytes2hex(sha256(read(joinpath(ROOT,f)))) for f in files)
end
end
