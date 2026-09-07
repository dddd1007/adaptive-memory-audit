include("Core.jl")
using .Reconstruction, Statistics
const R=Reconstruction
mode=isempty(ARGS) ? "formal" : ARGS[1]
outdir=mode=="formal" ? joinpath(R.ROOT,"outputs") : joinpath(R.ROOT,"outputs/smoke_summary")
mkpath(outdir)
rows=Dict{String,Any}[]
for file in sort(readdir(joinpath(R.ROOT,"outputs",mode);join=true))
    endswith(file,".csv")||continue
    lines=readlines(file);names=split(first(lines),",")
    for line in lines[2:end]
        r=Dict{String,Any}()
        for (name,value) in zip(names,split(line,","))
            number=tryparse(Float64,value);r[name]=isnothing(number) ? value : number
        end
        r["recovery_all"]=r["kind"]=="selection" ? (r["valid"]==1 ? r["correct"] : 0.) : NaN
        r["invalid_rate"]=1-r["valid"];push!(rows,r)
    end
end
length(rows)==(mode=="formal" ? 28800 : 288)||error("incomplete_run")
metrics=("recovery_all","correct","test_logloss","brier","state_rmse","prob_rmse","calibration_error","boundary","near_tie","parameter_abs_error","invalid_rate")
function stats(x)
    z=filter(isfinite,x);n=length(z)
    (n,n>0 ? mean(z) : NaN,n>1 ? std(z)/sqrt(n) : NaN)
end
function groupby(rows,keys)
    g=Dict{Tuple,Vector{Dict{String,Any}}}()
    for r in rows;push!(get!(g,Tuple(r[k] for k in keys),Dict{String,Any}[]),r);end
    g
end
out=NamedTuple[]
for (key,g) in sort(collect(groupby(rows,("family","environment","adaptivity","kind","spec")));by=first);
    for m in metrics
        n,mu,se=stats([r[m] for r in g])
        push!(out,(;family=key[1],environment=key[2],adaptivity=key[3],kind=key[4],spec=key[5],metric=m,n_total=length(g),n_metric=n,mean=mu,mcse=se))
    end
end
R.writecsv(joinpath(outdir,"cell_summary_julia.csv"),out)
out=NamedTuple[]
for (key,g) in sort(collect(groupby(rows,("family","environment","kind","spec")));by=first)
    low=Dict(r["rep"]=>r for r in g if r["adaptivity"]==0.)
    high=Dict(r["rep"]=>r for r in g if r["adaptivity"]==.7)
    Set(keys(low))==Set(keys(high))||error("unpaired")
    for m in metrics
        n,mu,se=stats([high[k][m]-low[k][m] for k in sort(collect(keys(low)))])
        push!(out,(;family=key[1],environment=key[2],kind=key[3],spec=key[4],metric=m,n_pairs_total=length(low),n_pairs_metric=n,difference=mu,mcse=se))
    end
end
R.writecsv(joinpath(outdir,"paired_policy_contrasts_julia.csv"),out)
out=NamedTuple[]
for (key,g) in sort(collect(groupby(filter(r->r["kind"]=="diagnostic",rows),("family","environment","adaptivity")));by=first)
    oracle=Dict(r["rep"]=>r for r in g if r["spec"]=="oracle")
    for (skey,sg) in sort(collect(groupby(g,("spec",)));by=first),m in ("test_logloss","brier","state_rmse","prob_rmse")
        n,mu,se=stats([r[m]-oracle[r["rep"]][m] for r in sg])
        push!(out,(;family=key[1],environment=key[2],adaptivity=key[3],spec=skey[1],metric=m,n=n,difference=mu,mcse=se))
    end
end
R.writecsv(joinpath(outdir,"diagnostic_oracle_contrasts_julia.csv"),out)
println("Julia summaries: ",length(rows)," rows; 792 cell metrics, 396 policy contrasts, 160 oracle contrasts.")
