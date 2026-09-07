include("Core.jl")
using .Reconstruction, Test
const R=Reconstruction
@testset "Reconstruction extension" begin
    @test R.multipliers("changing")==repeat(vcat(fill(.5,6),fill(1.5,6)),2)
    @test all(==(1),R.multipliers("constant"))
    for f in R.C["families"],e in R.C["environments"],a in R.C["adaptivities"]
        d=R.generate(1,f,e,a;smoke=true)
        @test d.y==R.generate(1,f,e,a;smoke=true).y
        @test all(x->0<x<1,d.probs)
        @test all(x->abs(x)<=2.25,d.d)
        @test all(x->x/.25==round(x/.25),d.d)
        @test d.states[:,1]==d.initial
        oracle=R.path(d,f,R.parameter(f))
        @test oracle.state_rmse==0.0
        @test oracle.prob_rmse==0.0
        @test oracle.brier>=0
        @test length(R.analyze(d))==9
        fit,grid=R.grid_fit(d)
        @test length(grid)==10
        # Full-sequence truth and numerical update correctness at the first step.
        for i in (1,120,240)
            expected,_=R.update(d.states[i,1],.8,d.probs[i,1],d.y[i,1],f,R.parameter(f),d.m[1])
            @test expected==d.states[i,2]
        end
        # No held-out response can affect training parameter/model selection.
        alt=merge(d,(y=copy(d.y),));alt.y[:,13:end].=1 .- alt.y[:,13:end]
        fit2,grid2=R.grid_fit(alt)
        @test grid==grid2
        @test (fit.selected,fit.parameter)==(fit2.selected,fit2.parameter)
        @test d.initial==R.generate(1,f,e,a==0 ? .7 : 0;smoke=true).initial
        @test all(row->row.valid==1,R.analyze(d))
    end
    d=R.generate(2,"fixed","constant",0.;smoke=true)
    # The a=0 policy cannot depend on the family-driven evolving belief.
    @test d.d==R.generate(2,"uncertainty","changing",0.;smoke=true).d
end
