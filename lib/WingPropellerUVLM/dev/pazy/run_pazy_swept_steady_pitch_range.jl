# Steady Pazy response for swept-wing native AeroBeams and UVLM comparisons.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_swept_steady_pitch_range.jl
# validation/verify_pazy_steady_sources.jl includes this file without running it.
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
include(joinpath(@__DIR__,"..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMStatic.jl"))
include(joinpath(@__DIR__,"PazySteadyNativeReference.jl"))
using DelimitedFiles
REPOSITORY_ROOT in LOAD_PATH || push!(LOAD_PATH,REPOSITORY_ROOT)
import JLD2
import Plots

# Run settings
plotOnly = false # true: replot the saved results without running

# ---------------------------------------------------------------------------
# Analysis parameters (same names and roles as dev/Pazy/S10 and S20 scripts)
# ---------------------------------------------------------------------------

# Root pitch angles [deg]; S20 cases add 0.5 deg, as in dev/Pazy/S20
const SWEPT_PITCH_RANGE = (0,1,3,5,7,10)

# Sweep angles [deg] (Pazy swept wings: 10 and 20)
const SWEPT_ANGLES_DEG = (10,20)

# Airspeed range [m/s]
const SWEPT_AIRSPEEDS = [1e-3; collect(1.0:70.0)]

# Output directory
const SWEPT_STUDY_DIRECTORY = joinpath(@__DIR__,"output","swept_steady_benchmark")

# Pazy structural model (native AeroBeams and AeroBeams + UVLM share it).
# The TE strain gauge below (element 12) assumes the :refined mesh.
const SWEPT_PAZY_OPTIONS = (;
    mesh=:refined,              # Mesh: :nominal or :refined
    tipMassConfig=:TE,          # Tip-mass configuration
    beamWingtipRod=true,        # Wingtip rod as a beam (true) or as inertia only (false)
    nElementsWingtipRod=16,     # Elements of the wingtip-rod beam
    tipRodInertiaCorrection=false)

# Native AeroBeams aerodynamic solver
const SWEPT_NATIVE_AERO_SOLVER = AeroBeams.Indicial()

# AeroBeams + UVLM steady solve
const SWEPT_UVLM_OPTIONS = (;
    # UVLM mesh and wake
    chordwise_panels=4,spanwise_panels=15,symmetric_wing=true,maximum_wake_rows=40,
    core_radius=1e-6,wake_shedding_fraction=0.1,aerodynamic_interaction=true,
    # Steady aerodynamic convergence (pseudo-time marching of the frozen geometry)
    aerodynamic_force_tolerance=1e-4,aerodynamic_circulation_tolerance=1e-4,
    # Fluid-structure fixed point
    maximum_static_iterations=100,static_relaxation=1.0,geometry_tolerance=1e-5,
    load_tolerance=1e-4,load_residual_force_floor=1e-6,
    consecutive_equilibrium_iterations=2,
    relaxation_mode=:anderson,anderson_depth=4,geometry_cap_chords=2.0,wake_reuse=true,
    # AeroBeams structural Newton solver
    newton_maximum_iterations=50,newton_absolute_tolerance=1e-8,newton_relative_tolerance=1e-8,
    newton_display_iterations=false,progress_frequency=1000)

# ---------------------------------------------------------------------------

function create_swept_pazy_model(airspeed,pitch_angle,sweep_angle; hasTipCorrection=true)
    return AeroBeams.create_Pazy(; SWEPT_PAZY_OPTIONS...,sweepAngle=sweep_angle,
        upright=true,pitchAngle=pitch_angle,airspeed,withWingtipRod=true,
        hasTipCorrection,aeroSolver=SWEPT_NATIVE_AERO_SOLVER)
end

function create_swept_pazy_uvlm_structure(sweep_angle)
    return create_pazy_uvlm_structure(
        create_swept_pazy_model(0.0,0.0,sweep_angle; hasTipCorrection=false)...;
        parameters=(; SWEPT_PAZY_OPTIONS...,sweepAngle=sweep_angle))
end

function swept_te_strain(model)
    wing = model.beams[1]
    # dev/Pazy: refined mesh element 12, experimental TE gauge 7 (40% span).
    gauge = 12
    strain = wing.elements[gauge].state.midpoint
    # Gauge coordinates on the upper surface at the aft edge of the spar.
    return 1e6 * (strain.γ[1] - strain.κ[2] * (2.25e-3 / 2) + strain.κ[3] * (50e-3 / 2))
end

function swept_uvlm_tip_aoa(problem)
    system = problem.state.system
    grid = system.grids[1]
    chord = normalize(grid[:,end,end] - grid[:,1,end])
    tipSpan = grid[:,1,end] + grid[:,end,end] - grid[:,1,end-1] - grid[:,end,end-1]
    normal = normalize(cross(chord,tipSpan))
    velocity = UVLM.freestream_velocity(system.freestream[])
    return atand(dot(velocity,normal),dot(velocity,chord))
end

function solve_swept_native_point(airspeed,pitchAngle,sweepAngle,x0)
    model,nElem,span = create_swept_pazy_model(airspeed,pitchAngle,sweepAngle)
    problem = AeroBeams.create_SteadyProblem(; model,x0)
    AeroBeams.solve!(problem)
    problem.systemSolver.loadStepState.convergedFinalSolution ||
        error("Native Pazy solve failed at sweep $(rad2deg(sweepAngle)) deg, pitch $(rad2deg(pitchAngle)) deg, $airspeed m/s")
    verify_pazy_vlm_def(model,airspeed,pitchAngle,sweepAngle)
    tip = model.beams[1].elements[end].state.nodal
    aoa = problem.loadstepHistory.aeroVariables[end][nElem].unsteadyKin.αₑ
    return (; oop=-100 * tip.u2[1] / span,twist=AeroBeams.twist_angle(tip.p2_b),
        strain=swept_te_strain(model),aoa=rad2deg(aoa),x=copy(problem.systemArrays.x))
end

function run_pazy_swept_steady_pitch_range(; outputDirectory=SWEPT_STUDY_DIRECTORY,
    sweepAngles=deg2rad.(collect(SWEPT_ANGLES_DEG)),pitches=SWEPT_PITCH_RANGE,
    airspeeds=SWEPT_AIRSPEEDS,uvlmOptions=SWEPT_UVLM_OPTIONS)

    @assert !isempty(sweepAngles) && all(isfinite,sweepAngles) "Use finite sweep angles"
    @assert all(angle -> any(supported -> isapprox(rad2deg(angle),supported; atol=1e-8),
        SWEPT_ANGLES_DEG),sweepAngles) "Pazy swept wings support 10° and 20°"
    @assert !isempty(airspeeds) && all(isfinite,airspeeds) && first(airspeeds) > 0 &&
        all(>(0),diff(airspeeds)) "Use finite, positive, increasing airspeeds"

    atmosphere = AeroBeams.standard_atmosphere(0)
    density = atmosphere.ρ
    mkpath(outputDirectory)
    columns = ["sweep_deg","pitch_deg","airspeed_m_s","dynamic_pressure_pa",
        "density_kg_m3","native_oop_pct","native_twist_deg","uvlm_oop_pct",
        "uvlm_twist_deg","uvlm_converged","uvlm_static_iterations","uvlm_wake_steps",
        "uvlm_geometry_residual","uvlm_load_residual","uvlm_wake_force_residual",
        "uvlm_wake_circulation_residual","uvlm_seconds","modeled_pitch_deg",
        "native_te_strain_ue","uvlm_te_strain_ue","native_tip_aoa_deg","uvlm_tip_aoa_deg"]
    failures = 0
    open(joinpath(outputDirectory,"steady_pitch_range.csv"),"w") do io
        writedlm(io,permutedims(columns),',')
        flush(io)
        for sweep_angle in sweepAngles
            sweep_deg = rad2deg(sweep_angle)
            _,span,chord,_,_ = AeroBeams.geometrical_properties_Pazy(; mesh=SWEPT_PAZY_OPTIONS.mesh,
                Λ=sweep_angle)
            for pitch in pitches
                angle = deg2rad(pitch + (sweep_deg ≈ 20 ? 0.5 : 0.0))
                native_guess = Float64[]
                previous = nothing
                previous_speed = 0.0
                pazy = create_swept_pazy_uvlm_structure(sweep_angle)
                for airspeed in airspeeds
                    println("Pazy sweep $sweep_deg deg, pitch $pitch deg, airspeed $airspeed m/s")
                    flush(stdout)
                    native = solve_swept_native_point(airspeed,angle,sweep_angle,native_guess)
                    native_guess = native.x

                    target = isnothing(previous) ? nothing :
                        previous.loads .* (airspeed / previous_speed)^2
                    time_step_chords = get(uvlmOptions,:time_step_chords,
                        1 / uvlmOptions.chordwise_panels)
                    dt = time_step_chords * chord / airspeed
                    elapsed = @elapsed uvlm = run_pazy_wing_uvlm_static(;
                        uvlmOptions...,density,airspeed,angle_of_attack=angle,
                        sweepAngle=sweep_angle,pazy_structure=pazy,warm_start=previous,
                        warm_start_target_loads=target,maximum_aerodynamic_time=1500dt,
                        minimum_aerodynamic_time=0.0,aerodynamic_window_time=8dt)
                    # Map from the unpitched UVLM frame into the wind tunnel frame.
                    tipDisplacement = uvlm.tip_displacement_A
                    uvlm_oop = uvlm.converged ?
                        100 * (-cos(angle) * tipDisplacement[1] + sin(angle) * tipDisplacement[2]) / span : NaN
                    uvlm_twist = uvlm.converged ? uvlm.tip_twist_degrees : NaN
                    uvlm_strain = uvlm.converged ? swept_te_strain(uvlm.structural_problem.model) : NaN
                    uvlm_aoa = uvlm.converged ? swept_uvlm_tip_aoa(uvlm.aerodynamic_problem) : NaN
                    writedlm(io,permutedims([sweep_deg,pitch,airspeed,
                        0.5 * density * airspeed^2,density,native.oop,native.twist,
                        uvlm_oop,uvlm_twist,Int(uvlm.converged),size(uvlm.history,1),
                        uvlm.total_aerodynamic_steps,uvlm.geometry_residual,uvlm.load_residual,
                        uvlm.history[end,12],uvlm.history[end,13],elapsed,rad2deg(angle),
                        native.strain,uvlm_strain,native.aoa,uvlm_aoa]),',')
                    flush(io)
                    if uvlm.converged
                        previous = merge(uvlm.warm_start,(aero=nothing,))
                        previous_speed = airspeed
                    else
                        failures += 1
                        @warn uvlm.termination_reason sweep_deg pitch airspeed
                        pazy = create_swept_pazy_uvlm_structure(sweep_angle)
                        previous = nothing
                    end
                end
            end
        end
    end
    return failures
end

function plot_pazy_swept_steady_pitch_range(outputDirectory=SWEPT_STUDY_DIRECTORY; saveSeparate=true)
    values,_ = readdlm(joinpath(outputDirectory,"steady_pitch_range.csv"),',',Float64;
        header=true)
    Plots.gr()
    common = (; framestyle=:axes,grid=true,gridalpha=0.15,guidefontsize=11,
        tickfontsize=9,left_margin=5Plots.mm,right_margin=3Plots.mm,
        bottom_margin=2Plots.mm,xlabel="Airspeed [m/s]",xlims=(0,70),xticks=0:10:70)
    colors = ("#800080","#0000ff","#00566d","#6c8c00","#ff8500","#ff0000")
    labels = ("Tip OOP disp. [% semispan]","Strains @ 40% span (με)","Tip angle of attack [deg]")
    quantities = ("tipOOP","eps","tipAoA")
    captionLabels = ("tip OOP displacement.","strains at spar TE (approximately 40% span).",
        "tip angle of attack.")
    nativeColumns = (6,19,21)
    uvlmColumns = (8,20,22)
    panels = Plots.Plot[]
    for response in eachindex(labels)
        captions = Plots.Plot[]
        for (column,sweep) in enumerate(SWEPT_ANGLES_DEG)
            rows = values[isapprox.(values[:,1],sweep; atol=1e-8),:]
            panel = Plots.plot(; common...,ylabel=labels[response],
                legend=response == 1 ? :topleft : false,legendfontsize=8)
            Plots.plot!(panel,[NaN],[NaN]; color=:black,lw=1.3,label="AeroBeams")
            Plots.plot!(panel,[NaN],[NaN]; color=:black,lw=1.7,ls=:dash,label="AeroBeams + UVLM")
            Plots.scatter!(panel,[NaN],[NaN]; color=:black,ms=3,msw=0,label="Exp.")
            for (pitch,color) in zip(SWEPT_PITCH_RANGE,colors)
                branch = rows[rows[:,2] .== pitch,:]
                Plots.plot!(panel,branch[:,3],branch[:,nativeColumns[response]];
                    color,lw=1.3,label="θ = $(pitch)°")
                Plots.plot!(panel,branch[:,3],branch[:,uvlmColumns[response]];
                    color,lw=1.7,ls=:dash,label=false)
                experimental = swept_experimental_data(sweep,pitch,response)
                errors = response == 3 ? (;) :
                    (; xerror=experimental[4,:],yerror=experimental[3,:])
                Plots.scatter!(panel,experimental[1,:],experimental[2,:]; errors...,
                    color,ms=2.6,msw=0,label=false)
            end
            if saveSeparate
                separate = Plots.plot(deepcopy(panel); size=(720,480),dpi=200)
                stem = joinpath(outputDirectory,"pazy_s$(sweep)_steady_pitch_range_$(quantities[response])")
                Plots.savefig(separate,stem * ".png")
                Plots.savefig(separate,stem * ".pdf")
            end
            push!(panels,panel)
            letter = 'a' + (2 * (response - 1) + column - 1)
            caption = Plots.plot(xlims=(0,1),ylims=(0,1),axis=false,ticks=false,grid=false,
                framestyle=:none,margin=0Plots.mm,legend=false)
            Plots.annotate!(caption,0.5,0.5,
                Plots.text("($letter) S$sweep, $(captionLabels[response])",10,"Times Bold"))
            push!(captions,caption)
        end
        append!(panels,captions)
    end
    layout = Plots.grid(6,2; heights=[0.29,0.043,0.29,0.043,0.29,0.044])
    figure = Plots.plot(panels...; layout,size=(1080,1030),dpi=200)
    stem = joinpath(outputDirectory,"pazy_s10_s20_steady_pitch_range")
    Plots.savefig(figure,stem * ".png")
    Plots.savefig(figure,stem * ".pdf")
    return figure
end

# The same sources, grouping, gauge, units and uncertainties as dev/Pazy.
function swept_experimental_data(sweep,pitch,response)
    directory = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS$sweep")
    if response == 3
        rows,_ = readdlm(joinpath(directory,"steady_tipaoa.csv"),',',Float64;header=true)
        return permutedims(rows[rows[:,1] .== pitch,2:3])
    end
    data = JLD2.load(joinpath(directory,"static_results.jld2"))
    group = findfirst(==(pitch),SWEPT_PITCH_RANGE)
    indices = (6group - 5):(group == 6 ? length(data["V"]) : 6group)
    _,span = AeroBeams.geometrical_properties_Pazy(; Λ=deg2rad(sweep),mesh=:refined)
    if response == 1
        scale = 1e-3 * 100 / span
        mean = scale .* data["tip"][indices,3]
        std = scale .* data["tip_std"][indices,3]
    else
        mean = data["strain_mean_TE"][indices,7]
        std = data["strain_std_TE"][indices,7]
    end
    return permutedims(hcat(data["V"][indices],mean,std,data["V_std"][indices]))
end
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    if !plotOnly
        LinearAlgebra.BLAS.set_num_threads(1)
        failures = run_pazy_swept_steady_pitch_range()
    end
    plot_pazy_swept_steady_pitch_range()
    plotOnly || iszero(failures) || error("$failures UVLM conditions did not converge")
end
