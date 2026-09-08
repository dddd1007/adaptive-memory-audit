include("Audit.jl")
using .Audit, Test, LinearAlgebra, Statistics
using .Audit.InformativeObservation
@testset "Observation audit invariants" begin
 @test length(Audit.cases())==11
 seeds=Set(Audit.DESIGN["formal_seed"]+1000*(i-1)+j for i in 1:3 for j in 1:200)
 for k in ("calibration_seed","holdout_seed"), i in 1:3
  @test !(Audit.DESIGN[k]+100*(i-1) in seeds)
 end
 for r in Audit.DESIGN["reliabilities"]
  c=Audit.configuration(r);v=c["population"]["baseline_error_variance"]
  @test isapprox(1/(1+v),r);@test isapprox(v/(1+v),1-r)
  d=simulate(c,Audit.DESIGN["smoke_seed"],0.,log(.81/.19);nseq=24);x=Audit.truth(c)
  f,g,H=objective(x,d,c,gl(16));f32=objective(x,d,c,gl(32))[1]
  @test abs(f-f32)<1e-7
  a=objective(x,d,c,gl(16);aware=true)[1]
  @test abs(a-f+sum(d.observed)*log(.81)+(length(d.observed)-sum(d.observed))*log(.19))<1e-7
  for j in 1:4
   e=zeros(4);e[j]=1e-5
   ng=(objective(x+e,d,c,gl(32))[1]-objective(x-e,d,c,gl(32))[1])/2e-5
   @test abs(ng-g[j])<1e-4
  end
  cl=Audit.actual_clips(d,c,Audit.DESIGN["smoke_seed"]);@test 0<=cl.opportunity_rate<=1
  pc=Audit.posterior_clips(x,d,c);@test 0<=pc.opportunity_rate<=pc.sequence_rate<=1
  d2=simulate(c,Audit.DESIGN["smoke_seed"],1.,1.;nseq=24)
  @test d.z0==d2.z0
 end
 c=Audit.configuration(.9);@test c==InformativeObservation.config()
 @test -.55*(-.65-.45)≈.605
end
