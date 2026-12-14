# Replay the measurements used by dev/Pazy/S0/S0MatchingAirspeedSweep.jl.
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
include(joinpath(@__DIR__,"run_pazy_s10_matching_airspeed_sweep.jl"))

# ---------------------------------------------------------------------------
# Analysis parameters (same names and roles as dev/Pazy/S0/S0MatchingAirspeedSweep.jl)
# ---------------------------------------------------------------------------

# Test (available: ID1008_v1, ID1008_v2, ID1009; reference data in test/referenceData/PazyS0)
testName = "ID1008_v2"

# Part of the test: :full (speed-up, AoA change and speed-down), :up or :down
runPart = :full

# Mesh: :nominal or :refined
mesh = :nominal

# Simulated duration from the start of the selected part [s]; nothing = whole part
duration = nothing

# Wingtip rod as a beam (true) or with its inertia only (false), and its number of elements
beamWingtipRod = true
nElementsWingtipRod = 16

# Native AeroBeams reference: time step [s], integration method, aerodynamic solver
# and structural damping coefficients
ΔtNative = 1e-4
integrationMethod = AeroBeams.GeneralizedAlpha(ρ∞=0.8)
aeroSolver = AeroBeams.Indicial()
μWing = 0.0
μRod = 0.0

# AeroBeams + UVLM: time step [s] and UVLM mesh/wake
Δt = 4e-4
chordwisePanels = 10
spanwisePanels = 20
wakeLengthChords = 5.0      # Retained wake length, in chords at the lowest airspeed
coreRadius = 1e-3
wakeSheddingFraction = 0.1

# AeroBeams + UVLM strong coupling: subiterations per step
couplingMaximumIterations = 100

# Progress printing, plots, and output directory
progressFrequency = 1000
makePlots = true
outputDirectory = joinpath(@__DIR__,"output","S0_matching_airspeed_sweep")

# ---------------------------------------------------------------------------

const S0_SWEEP_CHANNELS = ("time_s","airspeed_mps","root_aoa_deg","tip_oop_pct",
    "tip_twist_deg","gauge_le_ue","gauge_te_ue")

function s0_sweep_conditions(test_name,run_part,data,duration)
    if test_name == "ID1008_v1"
        upEnd,downStart = 42.0,48.0
        changes,angles = [44.6,46.5],[data["aoa_start"],4.0,data["aoa_end"]]
    elseif test_name == "ID1008_v2"
        upEnd,downStart = 38.0,43.0
        changes,angles = [38.6],[data["aoa_start"],data["aoa_end"]]
    elseif test_name == "ID1009"
        upEnd = downStart = 42.0
        changes,angles = Float64[],[data["aoa_start"]]
    else
        throw(ArgumentError("Choose ID1008_v1, ID1008_v2, or ID1009"))
    end
    t0,tEnd = first(data["t"]),last(data["t"])
    if run_part == :up
        tEnd = upEnd
    elseif run_part == :down
        t0 = downStart
    elseif run_part != :full
        throw(ArgumentError("Choose :full, :up, or :down"))
    end
    if duration !== nothing
        0 < duration <= tEnd-t0 || throw(ArgumentError("duration must fit within the selected record"))
        tEnd = t0+duration
    end
    bounds = [t0; filter(t -> t0 < t < tEnd,changes); tEnd]
    pitches = deg2rad.(angles)
    pitch(t) = pitches[1+searchsortedlast(changes,t)]
    return (; bounds,pitch)
end

function s0_sweep_row(t,speed,pitch,tip,gauge,span)
    return (t,speed,rad2deg(pitch),-100tip.u2[1]/span,
        AeroBeams.twist_angle(tip.p2_b),s10_sweep_strain(gauge,0.025),
        s10_sweep_strain(gauge,-0.025))
end

function s0_native_history(bounds,pitch,speed,span,gauge,timestep,rod;
    aeroSolver=AeroBeams.Indicial(),integrationMethod=AeroBeams.GeneralizedAlpha(ρ∞=0.8),
    μWing=0.0,μRod=0.0)
    direction(angle) = [sin(angle),cos(angle),0.0]
    model(angle,U) = first(AeroBeams.create_Pazy(; rod...,pitchAngle=0.0,
        flightDirection=direction(angle),tipLossPitchAngle=angle,airspeed=U,
        tipLossFunctionIsAirspeedDependent=true,aeroSolver,μWing,μRod))
    t0 = first(bounds)
    steady = AeroBeams.create_SteadyProblem(model=model(pitch(t0),speed(t0)))
    AeroBeams.solve!(steady)
    steady.systemSolver.loadStepState.convergedFinalSolution || error("AeroBeams trim failed")
    solver = AeroBeams.create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)
    previous = nothing
    x = steady.systemArrays.x
    rows = NTuple{7,Float64}[]
    nWing = steady.model.beams[1].discretization.nElements
    tracking = clamp(round(Int,2e-4/timestep),1,5)
    for (a,b) in zip(bounds[1:end-1],bounds[2:end])
        angle = pitch(a)
        steps = tracking * max(1,ceil(Int,(b-a)/(tracking*timestep)))
        dynamic = AeroBeams.create_DynamicProblem(; model=model(angle,speed),
            timeVector=collect(range(a,b;length=steps+1)),systemSolver=solver,x0=x,
            refDynamicProblem=previous,integrationMethod=deepcopy(integrationMethod),
            trackingFrequency=tracking,displayProgress=false)
        AeroBeams.solve!(dynamic)
        sol = dynamic.solutionHistory
        sol.index == length(sol.t)+1 || error("Native S0 sweep stopped in the segment from $a to $b s")
        for i in (isnothing(previous) ? 1 : 2):length(sol.t)
            t = sol.t[i]
            state = sol.states[i]
            push!(rows,s0_sweep_row(t,speed(t),angle,state[nWing].nodal,state[gauge].midpoint,span))
        end
        previous,x = dynamic,dynamic.systemArrays.x
    end
    return stack(rows;dims=1)
end

# Detect sustained oscillations in half-second, linearly detrended tip-twist
# windows. Exclude the prescribed pitch change and its immediate transient.
function s0_flutter_response_windows(history; rms_threshold=0.10, minimum_duration=1.0)
    t,pitch,twist = (view(history,:,j) for j in (1,3,5))
    changes = t[findall(!iszero,diff(pitch)) .+ 1]
    intervals = Tuple{Float64,Float64}[]
    start = nothing
    window = 0.5
    t0 = first(t)
    for a in t0:window:last(t)-window
        b = a+window
        indices = searchsortedfirst(t,a):searchsortedfirst(t,b)-1
        active = false
        if length(indices) >= 3 && all(c -> b <= c-window || a >= c+window,changes)
            x,y = view(t,indices),view(twist,indices)
            centered = x .- mean(x)
            residual = y .- mean(y)
            slope = sum(centered .* residual)/sum(abs2,centered)
            active = sqrt(mean(abs2,residual .- slope .* centered)) >= rms_threshold
        end
        if active
            start = isnothing(start) ? a : start
        elseif !isnothing(start)
            a-start >= minimum_duration && push!(intervals,(start,a))
            start = nothing
        end
    end
    if !isnothing(start)
        stop = t0+window*floor((last(t)-t0)/window)
        stop-start >= minimum_duration && push!(intervals,(start,stop))
    end
    return intervals
end

function plot_pazy_s0_matching_airspeed_sweep(results_file)
    return plot_pazy_s0_matching_airspeed_sweep(load(results_file),dirname(abspath(results_file)))
end

function plot_pazy_s0_matching_airspeed_sweep(saved::AbstractDict,directory)
    experiment = saved["experiment"]
    native,uvlm = get(saved,"native",nothing),saved["uvlm"]
    testName,mesh,runPart = saved["test_name"],saved["mesh"],saved["run_part"]
    gauge = saved["gaugeNumber"] == 7 ? "1/4-span" : "Near-root"
    labels = ("Airspeed [m/s]","Root pitch angle [deg]","Tip OOP disp. [% semispan]",
        "Tip twist [deg]","$gauge LE strains (με)","$gauge TE strains (με)")
    names = ("airspeed","root_aoa","tip_oop","tip_twist","gauge_le","gauge_te")
    tunnelTime,airspeed = experiment["airspeed"]
    limits = extrema(uvlm[:,1])
    colors = Plots.cgrad(:rainbow,3;categorical=true)
    tunnel = load(joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS0",testName*".jld2"))
    flutter = Tuple{String,Any,Vector{Tuple{Float64,Float64}}}[
        ("Exp. flutter",colors[2],collect(zip(tunnel["flutter_t_on"],tunnel["flutter_t_offset"])))]
    for (name,color,history) in (("AeroBeams",colors[1],native),("UVLM",:steelblue,uvlm))
        isnothing(history) && continue
        intervals = s0_flutter_response_windows(history)
        push!(flutter,("$name flutter response",color,intervals))
        println("$name flutter response windows [s]: $intervals")
    end
    paths = String[]
    for (j,(name,label)) in enumerate(zip(names,labels))
        figure = Plots.plot(; xlabel="Time [s]",ylabel=label,
            title="$testName, $mesh mesh, $runPart",xlims=limits,
            size=(900,600),dpi=150,framestyle=:box,tickfontsize=10,
            guidefontsize=14,titlefontsize=14,legendfontsize=10,
            legend=j == 4 ? :topleft : :topright,gridalpha=0.12)
        for (region,color,intervals) in flutter
            firstBand = true
            for (onset,offset) in intervals
                if isfinite(onset) && isfinite(offset) && max(onset,limits[1]) < min(offset,limits[2])
                    Plots.vspan!(figure,[max(onset,limits[1]),min(offset,limits[2])];
                        color,alpha=0.15,label=j == 1 && firstBand ? region : false)
                    firstBand = false
                end
            end
        end
        if j == 1
            Plots.plot!(figure,tunnelTime,airspeed; label="Airspeed",color=:black,linewidth=2)
        elseif j == 2
            Plots.plot!(figure,uvlm[:,1],uvlm[:,j+1]; label="Prescribed",color=:red,linewidth=2)
        else
            nativeStyle = (; color=colors[1],linewidth=2,alpha=0.65)
            experimentStyle = (; color=colors[2],linewidth=2,alpha=0.75)
            uvlmStyle = (; color=:steelblue,linewidth=1.2,alpha=0.45)
            # Legend order is independent of the traces' drawing order.
            for (entry,style) in (("AeroBeams",nativeStyle),("Exp.",experimentStyle),("UVLM",uvlmStyle))
                entry == "AeroBeams" && isnothing(native) && continue
                Plots.plot!(figure,[NaN],[NaN]; label=entry,style...)
            end
            Plots.plot!(figure,uvlm[:,1],uvlm[:,j+1]; label=false,uvlmStyle...)
            isnothing(native) || Plots.plot!(figure,native[:,1],native[:,j+1]; label=false,nativeStyle...)
            t,y = experiment[name]
            Plots.plot!(figure,t,y; label=false,experimentStyle...)
        end
        if j != 1
            twin = Plots.twinx(figure)
            Plots.plot!(twin,tunnelTime,airspeed; ylabel="Airspeed [m/s]",xlims=limits,
                color=:black,linewidth=2,label=false,grid=false,tickfontsize=10,guidefontsize=14)
        end
        path = joinpath(directory,name*".png")
        Plots.savefig(figure,path)
        push!(paths,path)
    end
    return paths
end

# Keyword defaults are the analysis parameters at the top of this file.
function run_pazy_s0_matching_airspeed_sweep(;
    test_name=testName,run_part=runPart,mesh=getglobal(@__MODULE__,:mesh),
    duration=getglobal(@__MODULE__,:duration),
    time_step=Δt,native_time_step=ΔtNative,chordwise_panels=chordwisePanels,
    spanwise_panels=spanwisePanels,wake_length_chords=wakeLengthChords,
    core_radius=coreRadius,wake_shedding_fraction=wakeSheddingFraction,
    progress_frequency=progressFrequency,make_plots=makePlots,
    coupling_maximum_iterations=couplingMaximumIterations,
    beam_wingtip_rod=beamWingtipRod,n_elements_wingtip_rod=nElementsWingtipRod,
    native_options=(; aeroSolver,integrationMethod,μWing,μRod),
    output_directory=outputDirectory)
    test_name in ("ID1008_v1","ID1008_v2","ID1009") || throw(ArgumentError("Unknown S0 test"))
    mesh in (:nominal,:refined) || throw(ArgumentError("Choose :nominal or :refined"))
    time_step > 0 && native_time_step > 0 || throw(ArgumentError("Timesteps must be positive"))
    coupling_maximum_iterations >= 2 || throw(ArgumentError("Strong coupling requires at least two iterations"))
    data = load(joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS0",test_name*".jld2"))
    (; bounds,pitch) = s0_sweep_conditions(test_name,run_part,data,duration)
    times,measured = data["t"],data["V"]
    speed(t) = LinearInterpolations.interpolate(times,measured,clamp(t,first(times),last(times)))
    t0,tEnd = first(bounds),last(bounds)
    duration = tEnd-t0
    _,span,chord,_ = AeroBeams.geometrical_properties_Pazy(; mesh)
    gaugeNumber = mesh == :nominal ? 7 : 2
    gaugeColumn = findfirst(==(gaugeNumber),data["strain_gauges"])
    gauge = data["strain_element_$(mesh)"][gaugeColumn]
    rod = (; mesh,beamWingtipRod=beam_wingtip_rod,nElementsWingtipRod=n_elements_wingtip_rod)
    nSteps = ceil(Int,duration/time_step)
    dt = duration/nSteps
    speeds = speed.(range(t0,tEnd;length=nSteps+1))
    peakSpeed = maximum(speeds)
    aero = (; density=1.225,chordwise_panels,spanwise_panels,symmetric_wing=true,
        maximum_wake_rows=max(1,ceil(Int,wake_length_chords*chord/(minimum(speeds)*dt))),
        core_radius,wake_shedding_fraction,aerodynamic_interaction=true)
    newton = (; newton_maximum_iterations=50,newton_absolute_tolerance=1e-8,
        newton_relative_tolerance=1e-8,newton_display_iterations=false,progress_frequency)
    trim = run_pazy_wing_uvlm_static(; rod...,aero...,newton...,
        airspeed=first(speeds),angle_of_attack=pitch(t0),
        time_step_chords=dt*first(speeds)/chord,maximum_aerodynamic_time=0.20,
        minimum_aerodynamic_time=0.05,aerodynamic_window_time=0.01,
        aerodynamic_force_tolerance=1e-4,aerodynamic_circulation_tolerance=1e-4,
        maximum_static_iterations=100,static_relaxation=0.3,geometry_tolerance=1e-5,
        load_tolerance=1e-4,consecutive_equilibrium_iterations=2)
    trim.converged || error("UVLM trim failed: $(trim.termination_reason)")
    uvlm = zeros(nSteps+1,length(S0_SWEEP_CHANNELS))
    lastAccepted = Ref(0)
    function observe(i,t,structure,aerodynamic)
        wing = structure.model.beams[1].elements
        absoluteTime = t0+t
        point = aerodynamic.operatingPoint
        uvlm[i,:] .= s0_sweep_row(absoluteTime,point.airspeed,point.angleOfAttack,
            wing[end].state.nodal,wing[gauge].state.midpoint,span)
        lastAccepted[] = i
    end
    observe(1,0.0,trim.structural_problem,trim.aerodynamic_problem)
    directory = joinpath(output_directory,test_name,string(mesh),string(run_part))
    mkpath(directory)
    header = permutedims(collect(S0_SWEEP_CHANNELS))
    try
        solve!(create_PazyUVLMProblem(; rod...,aero...,newton...,airspeed=peakSpeed,
            angle_of_attack=pitch(t0),angle_of_attack_profile=t->pitch(t0+t),
            airspeed_profile=t->speed(t0+t),initial_equilibrium=trim,accepted_step_callback=observe,
            sideslip=0.0,duration,time_step_chords=dt*peakSpeed/chord,settling_time=0.0,
            initial_airspeed_fraction=1.0,airspeed_ramp_duration=0.0,
            structural_integration=:gen_alpha,newton_always_update_jacobian=true,
            perturbation_amplitude=0.0,perturbation_duration=0.1,save_uvlm_history=false,
            uvlm_save_frequency=1,animation_frames=2,save_animation_history=false,
            save_structural_history=false,save_aerodynamic_load_history=false,
            coupling_maximum_iterations)).results
        lastAccepted[] == size(uvlm,1) &&
            isapprox(uvlm[end,1],tEnd;atol=dt/100,rtol=0) || error("UVLM did not finish the selected record")
    catch
        partial = joinpath(directory,"uvlm_partial.csv")
        writedlm(partial,vcat(header,uvlm[1:lastAccepted[],:]),',')
        println(stderr,"Accepted UVLM samples saved through t=$(uvlm[lastAccepted[],1]) s in $partial")
        rethrow()
    end
    writedlm(joinpath(directory,"uvlm.csv"),vcat(header,uvlm),',')
    native = s0_native_history(bounds,pitch,speed,span,gauge,native_time_step,rod; native_options...)
    cameraTime = data["t_cam"]
    experiment = Dict(
        "airspeed" => (times,measured),
        "tip_oop" => (cameraTime,data["tip_disp"][:,3] .* (0.1/span)),
        "tip_twist" => (cameraTime,data["twist"]),
        "gauge_le" => (times,-data["strain_LE"][:,gaugeColumn]),
        "gauge_te" => (times,-data["strain_TE"][:,gaugeColumn]))
    writedlm(joinpath(directory,"native.csv"),vcat(header,native),',')
    results_file = joinpath(directory,"comparison.jld2")
    jldsave(results_file; test_name,run_part,mesh,gaugeNumber,experiment,native,uvlm)
    make_plots && plot_pazy_s0_matching_airspeed_sweep(results_file)
    return results_file
end

# Run with the parameters at the top of this file. Optional command-line overrides:
#   julia run_pazy_s0_matching_airspeed_sweep.jl [testName [runPart [mesh]]]
#   julia run_pazy_s0_matching_airspeed_sweep.jl --plot-only path/to/comparison.jld2
if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && ARGS[1] == "--plot-only"
        plot_pazy_s0_matching_airspeed_sweep(ARGS[2])
    else
        run_pazy_s0_matching_airspeed_sweep(; test_name=get(ARGS,1,testName),
            run_part=Symbol(get(ARGS,2,string(runPart))),mesh=Symbol(get(ARGS,3,string(mesh))))
    end
end
