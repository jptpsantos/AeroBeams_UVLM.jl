# Time split of the strongly coupled Pazy UVLM-AeroBeams march (run_pazy_wing_uvlm.jl defaults).
# julia --threads=N --project=lib/WingPropellerUVLM/examples docs/history/uvlm_speedup_2026-12-15/measure_pazy_split.jl <duration_s>
using Profile, Printf, Statistics
const PAZY = normpath(joinpath(@__DIR__,"..","..","..","lib","WingPropellerUVLM","examples","pazy_aerobeams_coupled"))
include(joinpath(PAZY,"PazyWingUVLMCoupling.jl"))
using LinearAlgebra
println("Julia ",VERSION,", threads ",Threads.nthreads(),", BLAS threads ",BLAS.get_num_threads())

duration = length(ARGS) >= 1 ? parse(Float64,ARGS[1]) : 0.05
time_step_chords = 0.25
settings(duration) = (; mesh=:refined,sweepAngle=deg2rad(10.0),useAePW3Matrices=false,withWingtipRod=true,
    beamWingtipRod=false,nElementsWingtipRod=16,tipMassConfig=:TE,tipRodInertiaCorrection=true,
    airspeed=73,density=1.225,angle_of_attack=deg2rad(6.0),sideslip=0.0,
    initial_airspeed_fraction=1.0,airspeed_ramp_duration=0.0,duration,settling_time=0.0,
    chordwise_panels=10,spanwise_panels=20,time_step_chords,symmetric_wing=true,
    maximum_wake_rows=ceil(Int,5.0 / time_step_chords),core_radius=1e-6,wake_shedding_fraction=0.1,
    aerodynamic_interaction=true,save_uvlm_history=false,uvlm_save_frequency=1,
    newton_maximum_iterations=100,newton_absolute_tolerance=1e-4,newton_relative_tolerance=1e-4,
    newton_display_iterations=false,newton_always_update_jacobian=true,
    structural_integration=:newmark,generalized_alpha_rho_inf=0.9,
    perturbation_amplitude=1.0,perturbation_duration=0.01,animation_frames=2,progress_frequency=10^9,
    save_animation_history=false,save_structural_history=false,save_aerodynamic_load_history=false,
    coupling_scheme=:strong,surface_velocity=:finite_difference,coupling_maximum_iterations=300,
    coupling_relaxation=0.5,coupling_geometry_tolerance=1e-4,coupling_load_tolerance=1e-4,
    coupling_display_iterations=false)

# Warm-up (compilation)
solve!(create_PazyUVLMProblem(; settings(0.003)...))

problem = create_PazyUVLMProblem(; settings(duration)...)
Profile.clear()
Profile.init(n=10^7,delay=0.002)
t = @elapsed @profile solve!(problem)
result = problem.results
iterations = result.coupling_iterations[2:end]
@printf("%d steps in %.2f s (%.1f ms/step); coupling iterations mean %.2f, max %d\n",
    length(iterations),t,1e3t / length(iterations),mean(iterations),maximum(iterations))
println("iteration histogram: ",[count(==(k),iterations) for k in 1:maximum(iterations)])

open(joinpath(@__DIR__,"pazy_profile_flat.txt"),"w") do io
    Profile.print(IOContext(io,:displaysize => (10^5,400)); format=:flat,sortedby=:count,mincount=20)
end
