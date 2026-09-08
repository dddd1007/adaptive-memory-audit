include("Certified.jl")
using .Certified
mode=ARGS[1]
if mode=="observational_spaced";Certified.run_observational(architectures=("spaced",),suffix="_spaced")
elseif mode=="observational_tutor";Certified.run_observational(architectures=("tutor",),suffix="_tutor")
elseif mode=="mrt_spaced";Certified.run_mrt(architectures=("spaced",),suffix="_spaced")
elseif mode=="mrt_tutor";Certified.run_mrt(architectures=("tutor",),suffix="_tutor")
elseif mode=="context";Certified.run_oracle_and_context()
elseif mode=="dynamic";Certified.run_dynamic_recovery()
elseif mode=="stress";Certified.run_observation_selection_stress()
elseif mode=="smoke"
 for arch in ("spaced","tutor"),a in (0.,.7)
  r=Certified.certified_dynamic(20260903+9000000+(arch=="spaced" ? 0 : 2000000)+Int(1000a)*1000,a,arch)
  println(arch," ",a," ",r)
 end
end
Certified.save_checks(mode);println("Completed ",mode)
