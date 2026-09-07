include("Core.jl")
using .Reconstruction, TOML, Dates, InteractiveUtils, SHA
const R=Reconstruction
function main()
mode=isempty(ARGS) ? "smoke" : ARGS[1]
freeze=joinpath(R.ROOT,"config/frozen_manifest.toml")
if mode=="freeze"
    isfile(freeze)&&error("freeze_exists")
    open(freeze,"w") do io
        TOML.print(io,Dict("frozen_utc"=>string(now(UTC)),"julia_version"=>string(VERSION),"architecture"=>string(Sys.ARCH),"source_hashes"=>R.sourcehashes()))
    end
    println("Frozen ",freeze)
else
    shard=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 1
    shards=length(ARGS)>=3 ? parse(Int,ARGS[3]) : 1
    formal=mode=="formal"
    formal&&(TOML.parsefile(freeze)["source_hashes"]==R.sourcehashes()||error("source_changed_after_freeze"))
    mode in ("formal","smoke","benchmark")||error("mode")
    reps=formal ? (1:R.C["replications"]) : (1:4)
    out=joinpath(R.ROOT,"outputs",mode);mkpath(out)
    println("start_utc=",now(UTC)," julia=",VERSION," architecture=",Sys.ARCH," shard=",shard,"/",shards)
    t0=time();count=0;invalid=0
    for rep in reps
        mod(rep-1,shards)+1==shard||continue
        for family in R.C["families"],env in R.C["environments"],a in R.C["adaptivities"]
            cell=R.cellname(family,env,a);file=joinpath(out,cell*"_r"*lpad(rep,4,'0')*".csv")
            if isfile(file)
                length(readlines(file))==10||error("invalid_resume_file")
                formal && (strip(read(file*".sha256",String))==bytes2hex(sha256(read(file)))||error("resume_checksum_mismatch"))
                continue
            end
            data=R.generate(rep,family,env,a;smoke=!formal)
            rows=R.analyze(data)
            invalid+=sum(1-row.valid for row in rows);count+=1
            if (formal && rep in R.C["validation_replications"]) || (!formal && rep==1)
                R.exportdata(data,joinpath(R.ROOT,"validation/"*(formal ? "frozen" : "smoke"),cell*"_r"*lpad(rep,4,'0')))
            end
            R.writecsv(file,rows)
            formal && write(file*".sha256",bytes2hex(sha256(read(file)))*"\n")
        end
        rep%25==0&&println("rep=",rep," elapsed_seconds=",round(time()-t0,digits=2))
    end
    println("completed_datasets=",count," invalid_analyses=",invalid," elapsed_seconds=",round(time()-t0,digits=3)," peak_rss_bytes=",Sys.maxrss()," end_utc=",now(UTC))
    open(joinpath(R.ROOT,"logs",mode*"_shard"*string(shard)*"_runtime.txt"),"w") do io;versioninfo(io);end
end

end
main()
