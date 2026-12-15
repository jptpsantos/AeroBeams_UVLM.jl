# Swept Pazy wings (S10, S20): native AeroBeams and UVLM flutter onset versus root pitch.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_swept_flutter.jl
if !isdefined(@__MODULE__,:PazyFlutterSweep)
    include(joinpath(@__DIR__,"PazyFlutterSweep.jl"))
end
using .PazyFlutterSweep: run_pazy_flutter_sweep
using LinearAlgebra: BLAS
using DelimitedFiles: readdlm,writedlm

# Native AeroBeams Pazy options
sweep_angles_deg = (10,20)
tip_mass_configs = (:TE,:LE)
swept_meshes = (; S10=:refined,S20=:refined)
withWingtipRod = true
beamWingtipRod = true
nElementsWingtipRod = 16
tipRodInertiaCorrection = false

# Flight conditions and speed search
pitch_angles_deg = (0.,1.,3.,5.,7.,8.5,10.)
native_airspeeds_mps = 35.:1.:85.
uvlm_onset_offsets_mps = (-4.,-2.,0.,2.,4.)
density = 1.225                       # kg/m^3

# UVLM mesh
chordwise_panels = 10
spanwise_panels = 20
symmetric_wing = true

# Physical timestep: dt = time_step_chords * chord / airspeed.
match_wake_panel_chord = false
time_step_chords = 0.25

# Retained wake and UVLM solver controls
wake_length_chords = 5.0
core_radius = 1e-6                    # m
wake_shedding_fraction = 0.1
aerodynamic_interaction = true

# AeroBeams structural time integration for the coupled UVLM runs
structural_integration = :bdf2     # :newmark, :bdf2, or :gen_alpha
generalized_alpha_rho_inf = 0.9       # used only for :gen_alpha

# AeroBeams Newton-Raphson controls
newton_maximum_iterations = 100
newton_absolute_tolerance = 1e-4
newton_relative_tolerance = 1e-4
newton_display_iterations = false
newton_always_update_jacobian = true

# Coupling scheme and convergence
coupling_scheme = :strong
coupling_maximum_iterations = 300
coupling_relaxation = 0.5
coupling_geometry_tolerance = 1e-4
coupling_load_tolerance = 1e-4
coupling_display_iterations = false

# Time integration and pulse tests
duration = 2.0                        # s, rounded to the nearest timestep
pulse_start = 0.2                     # s
pulse_duration = 0.04                 # s
pulse_forces = (0.05,)                # N; two amplitudes also enable a zero-force reference
progress_frequency = 1000

# Static equilibrium controls used before each set of pulse tests
swept_equilibrium_options = (;
    maximum_aerodynamic_time=0.20,
    minimum_aerodynamic_time=0.05,
    aerodynamic_window_time=0.01,
    aerodynamic_force_tolerance=1e-4,
    aerodynamic_circulation_tolerance=1e-4,
    maximum_static_iterations=100,
    static_relaxation=0.3,
    geometry_tolerance=1e-5,
    load_tolerance=1e-4,
    consecutive_equilibrium_iterations=2,
    newton_maximum_iterations=50,
    newton_absolute_tolerance=1e-8,
    newton_relative_tolerance=1e-8,
    newton_display_iterations=false,
    progress_frequency=1000)

# Modal growth fit and flutter bracket refinement
swept_frequency_bands = (; TE=(12.,24.),LE=(24.,40.)) # Hz
swept_growth_options = (;
    windows=((0.50,1.20),(1.20,1.90)),
    block_time=0.24,
    frequency_tolerance=3.0,
    rate_atol=0.15,
    rate_rtol=0.25,
    minimum_rate=0.05,
    minimum_log_change=0.06,
    minimum_r_squared=0.85,
    minimum_snr=5.0,
    scale_rtol=0.30,
    mode_rtol=0.45,
    noise_floor=(1e-8,1e-5))
speed_tolerance = 0.5                 # m/s
maximum_refinements = 4
verify_resolution = false             # optional half-dt and longer-wake checks
wake_factor = 2.0
trim_atol = (2e-4,0.02,2.0)           # m, deg, microstrain
trim_rtol = 0.02

# Output
save_histories = false
plot_slice_boundaries = false
plot_comparison = true

# Run
run_method = :both                    # :both, :native or :uvlm
uvlm_center_mps = nothing             # :uvlm only: centre of the UVLM onset search, m/s
dry_run = false                       # true: check the configuration only
plot_only_directory = nothing         # path: replot a saved run instead of running

function swept_uvlm_settings()
    stepChords = match_wake_panel_chord ? 1/chordwise_panels : time_step_chords
    dynamicOptions = (; structural_integration,generalized_alpha_rho_inf,
        newton_maximum_iterations,newton_absolute_tolerance,
        newton_relative_tolerance,newton_display_iterations,newton_always_update_jacobian,
        coupling_scheme,coupling_maximum_iterations,coupling_relaxation,
        coupling_geometry_tolerance,coupling_load_tolerance,coupling_display_iterations,
        progress_frequency)
    return (; density,chordwise_panels,spanwise_panels,symmetric_wing,
        time_step_chords=stepChords,wake_length_chords,core_radius,wake_shedding_fraction,
        aerodynamic_interaction,duration,pulse_start,pulse_duration,pulse_forces,
        speed_tolerance,maximum_refinements,verify_resolution,wake_factor,trim_atol,trim_rtol,
        save_histories,plot_results=plot_slice_boundaries,growth_options=swept_growth_options,
        dynamic_options=dynamicOptions,equilibrium_options=swept_equilibrium_options)
end

function swept_flutter_output_group(method,dynamicOptions)
    method == :native && return "native"
    integration = get(dynamicOptions,:structural_integration,:newmark)
    if integration == :gen_alpha
        rho = get(dynamicOptions,:generalized_alpha_rho_inf,0.8)
        return "gen_alpha_rho_" * PazyFlutterSweep.number_tag(rho)
    end
    integration in (:newmark,:bdf2) ||
        throw(ArgumentError("Choose :newmark, :bdf2 or :gen_alpha for the swept-flutter runner"))
    return String(integration)
end

function swept_native_onset(A,speeds,pitchAngle,modelOptions,outputDirectory)
    eigensolutions = A.EigenSolution[]
    tipDisplacements = Float64[]
    nElem, = A.geometrical_properties_Pazy(;
        Λ=modelOptions.sweepAngle,mesh=modelOptions.mesh)
    x0 = Float64[]
    open(joinpath(outputDirectory,"native_cases.csv"),"w") do io
        println(io,"speed_mps,status,tip_out_of_plane_m")
        for speed in speeds
            println("Native AeroBeams at $speed m/s")
            try
                model,_ = A.create_Pazy(; modelOptions...,pitchAngle,airspeed=speed,
                    aeroSolver=A.Indicial(),μWing=5e-6,μRod=5e-5)
                problem = A.create_EigenProblem(; model,eigenmethod=:krylovkit,
                    nev=modelOptions.mesh == :nominal ? 50 : 60,x0)
                A.solve!(problem)
                problem.systemSolver.loadStepState.convergedFinalSolution ||
                    error("Native equilibrium failed to converge")
                displacement = -problem.loadstepHistory.states[end][nElem].nodal.u2[1]
                x0 = copy(problem.systemArrays.x)
                push!(eigensolutions,problem.eigensolution)
                push!(tipDisplacements,displacement)
                println(io,"$speed,solved,$displacement")
                flush(io)
            catch err
                err isa InterruptException && rethrow()
                println(io,"$speed,failed,NaN")
                open(joinpath(outputDirectory,"native_failure.txt"),"w") do log
                    showerror(log,err,catch_backtrace())
                end
                @warn "Native sweep stopped at a failed speed" speed exception=err
                break
            end
        end
    end
    n = length(eigensolutions)
    status = n < length(speeds) ? :incomplete : :no_crossing
    if n >= 2
        frequencies,growth,_ = A.mode_tracking(eigensolutions)
        frequencies,growth,_ = A.filter_tracked_modes(frequencies,growth;
            fmin=2π*3.75,fmax=2π*50,maxTracks=3)
        open(joinpath(outputDirectory,"native_modes.csv"),"w") do io
            println(io,"speed_mps,track,frequency_hz,growth_per_s")
            for j in 1:n, i in axes(frequencies,1)
                println(io,"$(speeds[j]),$i,$(frequencies[i,j]/(2π)),$(growth[i,j])")
            end
        end
        onset,frequency,_,tipDisplacement = A.find_flutter(
            speeds[1:n],frequencies,growth,tipDisplacements)
        if any((frequencies[:,1] .> 0) .& (growth[:,1] .> 0))
            status = :unstable_at_min_speed
        elseif !isempty(onset)
            return (; status=:resolved,speed=first(onset),frequency=first(frequency)/(2π),
                tip=first(tipDisplacement))
        elseif isempty(frequencies) || any((frequencies .<= 0) .| .!isfinite.(frequencies) .| .!isfinite.(growth))
            status = :unresolved_modes
        end
    end
    return (; status,speed=NaN,frequency=NaN,tip=NaN)
end

function swept_uvlm_onset(result)
    cases = sort!(filter(c -> c.variant == :fine,result.equilibrium_cases);by=c -> c.speed_mps)
    onset = findfirst(b -> b.transition == :onset,result.boundaries)
    status = any(c -> c.status == :failed,cases) ? :incomplete :
        all(c -> c.status == :decay,cases) ? :no_crossing : :unresolved
    if first(cases).status == :growth
        status = :unstable_at_min_speed
    elseif !isnothing(onset)
        boundary = result.boundaries[onset]
        lower,upper = boundary.lower_speed_mps,boundary.upper_speed_mps
        a = only(filter(c -> c.speed_mps == lower,cases))
        b = only(filter(c -> c.speed_mps == upper,cases))
        # An earlier failed or unresolved case can conceal the first onset.
        status = all(c -> c.status == :decay,filter(c -> c.speed_mps < lower,cases)) ?
            boundary.status : :earlier_speeds_unresolved
        speed = status in (:resolved,:resolved_at_test_resolution) ? boundary.estimate_mps : NaN
        fraction = (speed-lower)/(upper-lower)
        return (; status,lower,upper,speed,
            frequency=a.frequency_hz+fraction*(b.frequency_hz-a.frequency_hz),
            tip=a.trim_bending_m+fraction*(b.trim_bending_m-a.trim_bending_m))
    end
    return (; status,lower=NaN,upper=NaN,speed=NaN,frequency=NaN,tip=NaN)
end

function swept_model_options(sweep,config)
    return (; mesh=sweep == 10 ? swept_meshes.S10 : swept_meshes.S20,
        sweepAngle=deg2rad(sweep),withWingtipRod,beamWingtipRod,
        nElementsWingtipRod,tipMassConfig=config,tipRodInertiaCorrection)
end

function swept_uvlm_controls(angle,speeds,frequencyBand,uvlmOptions,modelOptions)
    seed = speeds[cld(length(speeds),2)]
    slices = ((angle_deg=angle,pilot_speed=seed,speeds=speeds,
        lco_seed=seed,lco_limits=(first(speeds),last(speeds))),)
    defaults = swept_uvlm_settings()
    controls = merge(defaults,uvlmOptions)
    if iszero(angle) && length(controls.pulse_forces) == 1 && !haskey(uvlmOptions,:pulse_start)
        # The zero-incidence trim is unloaded. Excite it on the first step
        # so Newton does not spend a settling interval resolving roundoff loads.
        controls = merge(controls,(; pulse_start=0.0))
    end
    growthOptions = merge(defaults.growth_options,(; frequency_band=frequencyBand),
        get(uvlmOptions,:growth_options,(;)))
    dynamicOptions = merge(defaults.dynamic_options,get(uvlmOptions,:dynamic_options,(;)))
    equilibriumOptions = merge(defaults.equilibrium_options,get(uvlmOptions,:equilibrium_options,(;)))
    return (; controls...,growth_options=growthOptions,slices,model_options=modelOptions,
        dynamic_options=dynamicOptions,equilibrium_options=equilibriumOptions,stage=:equilibrium)
end

"""
    run_pazy_swept_flutter(; sweep_degrees, tip_configs, angles_deg, speeds_mps, ...)

Compare fixed-speed UVLM pulse tests with the native S10/S20 eigenanalysis.
Set `uvlm_options` to override discretization and fit controls for a study.
Default output folders are grouped by structural integrator, with a fresh
run directory for every invocation. An explicit `output_directory` must be new.
The default frequency bands target the LE and TE flutter modes separately.
"""
function run_pazy_swept_flutter(; sweep_degrees=sweep_angles_deg,tip_configs=tip_mass_configs,
    angles_deg=pitch_angles_deg,speeds_mps=native_airspeeds_mps,
    frequency_bands=swept_frequency_bands,uvlm_options=(;),
    uvlm_speed_offsets_mps=uvlm_onset_offsets_mps,uvlm_center_mps=nothing,
    output_directory=nothing,method=:both,dry_run=false,plot_results=plot_comparison)
    sweeps = Int.(collect(sweep_degrees))
    configs = collect(tip_configs)
    angles = Float64.(collect(angles_deg))
    speeds = Float64.(collect(speeds_mps))
    !isempty(sweeps) && allunique(sweeps) && all(in((10,20)),sweeps) ||
        throw(ArgumentError("Choose distinct sweep angles from 10 and 20 degrees"))
    !isempty(configs) && allunique(configs) && all(in((:TE,:LE)),configs) ||
        throw(ArgumentError("Choose distinct tip-mass configurations from :TE and :LE"))
    !isempty(angles) && allunique(angles) && all(isfinite,angles) ||
        throw(ArgumentError("Supply distinct finite root incidences"))
    length(speeds) >= 3 && all(u -> isfinite(u) && u > 0,speeds) && all(>(0),diff(speeds)) ||
        throw(ArgumentError("Supply at least three strictly increasing positive airspeeds"))
    method in (:both,:native,:uvlm) || throw(ArgumentError("Choose :both, :native or :uvlm"))
    offsets = Float64.(collect(uvlm_speed_offsets_mps))
    length(offsets) >= 3 && all(isfinite,offsets) && all(>(0),diff(offsets)) &&
        first(offsets) < 0 < last(offsets) ||
        throw(ArgumentError("Supply at least three increasing UVLM offsets spanning zero"))
    if method == :uvlm
        uvlm_center_mps isa Real && isfinite(uvlm_center_mps) && uvlm_center_mps+first(offsets) > 0 ||
            throw(ArgumentError("UVLM-only mode requires a positive speed grid around uvlm_center_mps"))
    end

    schedule = [(; sweep,config,angle) for sweep in sweeps for config in configs for angle in angles]
    println("$(length(schedule)) slices ($method), $(length(speeds)) native speeds per slice")
    println("Julia threads: ",Threads.nthreads())
    println("Sweeps [deg] $sweeps, configurations $configs, incidences [deg] $angles")
    println("Native airspeeds [m/s] $speeds")
    settings = merge(swept_uvlm_settings(),uvlm_options)
    outputGroup = swept_flutter_output_group(method,settings.dynamic_options)
    if method != :native
        println("UVLM structural integrator: $outputGroup")
        println("UVLM duration: $(settings.duration) s, timestep: $(settings.time_step_chords) chords per step")
        println("UVLM offsets from onset [m/s]: $offsets")
    end
    if dry_run
        if method != :native
            for (; sweep,config,angle) in schedule
                testSpeeds = (method == :uvlm ? uvlm_center_mps : last(speeds)) .+ offsets
                controls = swept_uvlm_controls(angle,testSpeeds,getproperty(frequency_bands,config),
                    uvlm_options,swept_model_options(sweep,config))
                run_pazy_flutter_sweep(; controls...,dry_run=true)
            end
        end
        return (; schedule,speeds)
    end

    root = if isnothing(output_directory)
        parent = mkpath(joinpath(@__DIR__,"output","swept_flutter",outputGroup))
        mktempdir(parent; prefix="run_",cleanup=false)
    else
        path = abspath(output_directory)
        mkpath(dirname(path))
        mkdir(path)
    end
    println("Flutter comparison outputs: $root")
    open(joinpath(root,"settings.txt"),"w") do io
        println(io,"Method: $method\nJulia threads: $(Threads.nthreads())")
        println(io,"Schedule: $schedule\nSpeeds [m/s]: $speeds")
        println(io,"UVLM offsets [m/s]: $offsets\nExplicit UVLM center [m/s]: $uvlm_center_mps")
        println(io,"UVLM frequency bands [Hz]: $frequency_bands\nUVLM overrides: $uvlm_options")
        if method != :native
            println(io,"UVLM structural integrator: $outputGroup")
        end
        println(io,"UVLM pulse forces [N]: $(get(uvlm_options,:pulse_forces,pulse_forces))")
        println(io,"Native uses benchmark gravity, Kelvin–Voigt damping and VLM tip loss.")
        println(io,"The UVLM coupling uses zero gravity and zero structural damping.")
    end
    previousThreads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        if method != :uvlm
            PazyFlutterSweep.Stepped.load_backend()
        end
        Base.invokelatest(run_swept_flutter_cases,schedule,speeds,frequency_bands,uvlm_options,
            offsets,uvlm_center_mps,root,method)
    finally
        BLAS.set_num_threads(previousThreads)
    end
    plot_results && plot_pazy_swept_flutter(root)
    return root
end

function run_swept_flutter_cases(schedule,speeds,frequencyBands,uvlmOptions,offsets,explicitCenter,root,method)
    open(joinpath(root,"flutter_onset_comparison.csv"),"w") do io
        println(io,"sweep_deg,tip_config,angle_deg,mesh,uvlm_status,uvlm_lower_mps,uvlm_upper_mps,uvlm_onset_mps,uvlm_frequency_hz,uvlm_tip_m,native_status,native_onset_mps,native_frequency_hz,native_tip_m,uvlm_minus_native_mps")
        for (; sweep,config,angle) in schedule
            directory = mkpath(joinpath(root,"S$sweep",string(config),
                "aoa$(PazyFlutterSweep.number_tag(angle))"))
            println("S$sweep $config at $angle deg")
            modelOptions = swept_model_options(sweep,config)
            native = (; status=:skipped,speed=NaN,frequency=NaN,tip=NaN)
            if method != :uvlm
                A = PazyFlutterSweep.Stepped.PazyBifurcation.AeroBeams
                native = swept_native_onset(A,speeds,deg2rad(angle),modelOptions,directory)
            end
            uvlm = (; status=:skipped,lower=NaN,upper=NaN,speed=NaN,frequency=NaN,tip=NaN)
            center = method == :uvlm ? explicitCenter : native.speed
            if method != :native && isfinite(center) && center+first(offsets) > 0
                targetSpeeds = center .+ offsets
                println("UVLM speeds around $center m/s: $targetSpeeds")
                controls = swept_uvlm_controls(angle,targetSpeeds,getproperty(frequencyBands,config),
                    uvlmOptions,modelOptions)
                result = run_pazy_flutter_sweep(; controls...,dry_run=false,
                    output_directory=joinpath(directory,"uvlm"))
                uvlm = swept_uvlm_onset(result)
            elseif method == :both
                uvlm = merge(uvlm,(; status=:no_native_target))
            end
            writedlm(io,reshape([sweep,config,angle,modelOptions.mesh,uvlm.status,
                uvlm.lower,uvlm.upper,uvlm.speed,uvlm.frequency,uvlm.tip,native.status,
                native.speed,native.frequency,native.tip,uvlm.speed-native.speed],1,:),',')
            flush(io)
        end
    end
end

function plot_pazy_swept_flutter(output_directory)
    ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
    @eval import Plots
    return Base.invokelatest(write_swept_flutter_plots,abspath(output_directory))
end

function write_swept_flutter_plots(directory)
    rows,header = readdlm(joinpath(directory,"flutter_onset_comparison.csv"),',',Any;header=true)
    columns = Dict(name => i for (i,name) in enumerate(vec(header)))
    referenceRoot = normpath(joinpath(@__DIR__,"..","..","..","..","test","referenceData"))
    paths = String[]
    for sweep in sort!(unique(Int.(rows[:,columns["sweep_deg"]])))
        reference,referenceHeader = readdlm(joinpath(referenceRoot,"PazyS$sweep","flutter_onset.csv"),',',Any;header=true)
        referenceColumns = Dict(name => i for (i,name) in enumerate(vec(referenceHeader)))
        panels = [Plots.plot(; ylabel,legend=i == 1 ? :bottomleft : false) for
            (i,ylabel) in enumerate(("Flutter speed [m/s]","Flutter frequency [Hz]"))]
        Plots.plot!(panels[1]; title="S$sweep swept Pazy")
        Plots.plot!(panels[2]; xlabel="Root pitch angle [deg]")
        for (panel,uvlmColumn,nativeColumn,referenceColumn) in zip(panels,
            ("uvlm_onset_mps","uvlm_frequency_hz"),("native_onset_mps","native_frequency_hz"),
            ("Uf_ms","omegaf_Hz"))
            for (label,style,marker) in (("AeroBeams",:solid,:none),
                ("UVLM",:dash,:diamond),("Experiment",:dashdot,:circle))
                Plots.plot!(panel,[NaN],[NaN]; label,linestyle=style,marker,color=:black)
            end
            for (config,color) in (("LE",:purple),("TE",:red))
                selected = (rows[:,columns["sweep_deg"]] .== sweep) .&
                    (rows[:,columns["tip_config"]] .== config)
                data = rows[selected,:]
                isempty(data) && continue
                order = sortperm(data[:,columns["angle_deg"]])
                angles = Float64.(data[order,columns["angle_deg"]])
                Plots.plot!(panel,[NaN],[NaN]; label="$config weight",color)
                Plots.plot!(panel,angles,Float64.(data[order,columns[nativeColumn]]);
                    label=false,color,linewidth=2,marker=:circle,markersize=2)
                Plots.plot!(panel,angles,Float64.(data[order,columns[uvlmColumn]]);
                    label=false,color,linewidth=2,linestyle=:dash,marker=:diamond,markersize=4)
                selectedReference = reference[:,referenceColumns["config"]] .== config
                referencePitch = Float64.(reference[selectedReference,referenceColumns["aoa_deg"]])
                referenceValues = Float64.(reference[selectedReference,referenceColumns[referenceColumn]])
                Plots.plot!(panel,referencePitch,referenceValues; label=false,color,
                    linestyle=:dashdot,marker=:circle,markercolor=:white,markerstrokecolor=color,
                    markersize=4)
            end
        end
        figure = Plots.plot(panels...; layout=(2,1),link=:x,size=(800,560))
        path = joinpath(directory,"S$(sweep)_flutter_onset_vs_aoa.png")
        Plots.savefig(figure,path)
        push!(paths,path)
        println("Flutter comparison figure: $path")
    end
    return paths
end

# Runs only when this file is executed directly; including it loads the functions.
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    if !isnothing(plot_only_directory)
        plot_pazy_swept_flutter(plot_only_directory)
    elseif run_method == :uvlm
        run_pazy_swept_flutter(; method=:uvlm,uvlm_center_mps)
    else
        run_method in (:both,:native) || throw(ArgumentError("run_method must be :both, :native or :uvlm"))
        run_pazy_swept_flutter(; method=run_method,dry_run)
    end
end
