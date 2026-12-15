# UVLM stage timings for the Chang twin-propeller case (BD: eta 0.42 and 0.83).
# julia --threads=6 --project=lib/WingPropellerUVLM docs/history/uvlm_speedup_2026-12-15/measure_uvlm_stages.jl <interaction:true|false> <steps>
using LinearAlgebra, Printf

const EXAMPLE = normpath(joinpath(@__DIR__,"..","..","..","lib","WingPropellerUVLM","examples","wing_propeller_aeroelastic"))
include(joinpath(EXAMPLE,"src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic
using WingPropellerUVLM
const W = WingPropellerUVLM

interactionOn = length(ARGS) >= 1 ? parse(Bool,ARGS[1]) : false
stepTarget = length(ARGS) >= 2 ? parse(Int,ARGS[2]) : 76
println("Julia ",VERSION,", threads ",Threads.nthreads(),", BLAS threads ",BLAS.get_num_threads(),
    ", interaction ",interactionOn)

# dt for 5 deg azimuth at 82 m/s: trim rpm 1232.633 at 65 m/s scaled with airspeed
rpm = 1232.63301527 * 82 / 65
dtGuess = deg2rad(5.0) / (rpm * 2π / 60)
parameters = override_settings(reference_parameters(:chang);
    simulation=(; freestream_speed_mps=82.0,azimuth_step_deg=5.0,end_time_s=stepTarget * dtGuess,
        interaction_on=interactionOn,structural_load=:total),
    wake=(; propeller_revolutions=1.0),
    coupling=(; scheme=:implicit_predictor_corrector))
case = create_case(:chang,parameters; element_count=30,propeller_attachment_eta=[0.42,0.83])
problem = create_WingPropellerProblem(case,parameters)
println(length(problem.time) - 1," steps, dt = ",problem.time_steps[1])

tSolve = @elapsed solve!(problem; verbose=true)
@printf("solve!: %.1f s for %d steps (includes compilation)\n",tSolve,length(problem.time) - 1)

uvlm = problem.uvlm
system = uvlm.system
fs = uvlm.fs_vec[end]
ref = system.reference[]
nwake = copy(uvlm.iwake)
Nb = sum(length,system.surfaces)
Nw = sum(nwake[i] * size(system.surfaces[i],2) for i in eachindex(nwake))
println("surfaces ",length(system.surfaces),", Nb = ",Nb,", Nw (active) = ",Nw,", wake rows ",nwake)

common = (; symmetric=system.symmetric,surface_id=system.surface_id,
    trailing_vortices=system.trailing_vortices,xhat=system.xhat[],
    interaction_id=uvlm.surface_interaction_id,interaction=interactionOn)

function best(f; n=3)
    f()
    minimum(@elapsed(f()) for _ in 1:n)
end

for threaded in (false,true)
    tAIC = best(() -> W.influence_coefficients!(system.AIC,system.surfaces;
        wake_shedding_locations=system.wake_shedding_locations,threaded,common...))
    tRHS = best(() -> W.normal_velocity!(system.w,system.surfaces,system.wakes,ref,fs;
        additional_velocity=nothing,Vcp=system.Vcp,nwake,wake_finite_core=system.wake_finite_core,
        threaded,common...))
    tNF = best(() -> W.near_field_forces!(system.properties,system.surfaces,system.wakes,ref,fs,system.Γ;
        dΓdt=system.dΓdt,additional_velocity=nothing,Vh=system.Vh,Vv=system.Vv,nwake,
        wake_finite_core=system.wake_finite_core,wake_shedding_locations=system.wake_shedding_locations,
        chord_force_buffers=system.chord_seg_forces,span_force_buffers=system.span_seg_forces,
        unsteady_force_buffers=system.unsteady_forces,span_velocity_buffers=system.span_force_velocities,
        threaded,common...))
    tWake = best(() -> W.get_wake_velocities!(system.V,system.surfaces,system.wakes,ref,fs,system.Γ,
        nothing,system.Vte,system.symmetric,uvlm.repeated_points,nwake,system.surface_id,
        system.wake_finite_core,system.wake_shedding_locations,system.trailing_vortices,system.xhat[];
        interaction_id=uvlm.surface_interaction_id,interaction=interactionOn,threaded))
    @printf("threaded=%-5s AIC %8.1f ms | RHS (wake->cp) %8.1f ms | near field %8.1f ms | wake velocities %8.1f ms\n",
        threaded,1e3tAIC,1e3tRHS,1e3tNF,1e3tWake)
end

Γ = similar(system.Γ)
for blasThreads in (1,6)
    BLAS.set_num_threads(blasThreads)
    tLU = best(() -> W.circulation!(Γ,system.AIC,system.w,system.AICfactor,system.ipiv))
    @printf("LU solve, BLAS threads %d: %.2f ms\n",blasThreads,1e3tLU)
end
nnzAIC = count(!iszero,system.AIC)
@printf("AIC nonzero fraction %.3f\n",nnzAIC / length(system.AIC))

# Full trial and commit on a private copy
trialSystem = deepcopy(system)
tTrial = best(() -> begin
    W.copy_system!(trialSystem,system)
    W.propagate_system!(trialSystem,fs,problem.time_steps[end];
        additional_velocity=nothing,repeated_points=uvlm.repeated_points,nwake,eta=0.1,
        calculate_influence_matrix=true,near_field_analysis=true,derivatives=false,
        interaction_id=uvlm.surface_interaction_id,interaction=interactionOn,advance_wake=false)
end)
tCommit = best(() -> begin
    W.copy_system!(trialSystem,system)
    W.advance_wake!(trialSystem,fs,problem.time_steps[end];
        repeated_points=uvlm.repeated_points,nwake,
        interaction_id=uvlm.surface_interaction_id,interaction=interactionOn)
end)
@printf("full trial (threaded backend) %.1f ms, backend wake commit %.1f ms\n",1e3tTrial,1e3tCommit)

# Raw kernel rate: segment evaluations per second for the bound-vortex kernel
let
    nR,nS = 2000,2000
    rr = [W.SVector(rand(),rand(),rand()) for _ in 1:nR]
    a = [W.SVector(rand(),rand(),rand()) for _ in 1:nS]
    b = [W.SVector(rand(),rand(),rand()) for _ in 1:nS]
    function sweep(rr,a,b,finite)
        s = zero(eltype(rr))
        for r in rr, k in eachindex(a)
            s += W.bound_induced_velocity(r - a[k],r - b[k],finite,1e-3)
        end
        s
    end
    for finite in (false,true)
        t = best(() -> sweep(rr,a,b,finite))
        @printf("bound_induced_velocity finite_core=%-5s: %.2f ns per segment (serial)\n",finite,1e9t / (nR * nS))
    end
end
