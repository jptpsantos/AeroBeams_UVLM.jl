# Replay the measurements used by dev/Pazy/S0/S0MatchingAirspeedSweep.jl.
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
include(joinpath(@__DIR__,"run_pazy_s10_matching_airspeed_sweep.jl"))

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

function s0_native_history(bounds,pitch,speed,span,gauge,timestep,rod)
    direction(angle) = [sin(angle),cos(angle),0.0]
    model(angle,U) = first(AeroBeams.create_Pazy(; rod...,pitchAngle=0.0,
        flightDirection=direction(angle),tipLossPitchAngle=angle,airspeed=U,
        tipLossFunctionIsAirspeedDependent=true,aeroSolver=AeroBeams.Indicial(),
        μWing=0.0,μRod=0.0))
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
            refDynamicProblem=previous,integrationMethod=AeroBeams.GeneralizedAlpha(ρ∞=0.8),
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

function plot_pazy_s0_matching_airspeed_sweep(results_file)
    saved = load(results_file)
    experiment = saved["experiment"]
    native,uvlm = saved["native"],saved["uvlm"]
    directory = dirname(abspath(results_file))
    labels = ("Airspeed [m/s]","Root AoA [deg]","Tip OOP [% semispan]",
        "Tip twist [deg]","LE strain [με]","TE strain [με]")
    names = ("airspeed","root_aoa","tip_oop","tip_twist","gauge_le","gauge_te")
    paths = String[]
    for (j,(name,label)) in enumerate(zip(names,labels))
        figure = Plots.plot(; xlabel="Tunnel time [s]",ylabel=label,
            title="Pazy S0 | $(saved["test_name"]) | $(saved["run_part"])",
            xlims=(first(uvlm[:,1]),last(uvlm[:,1])),legend=:best)
        Plots.plot!(figure,native[:,1],native[:,j+1]; label="AeroBeams",color=:blue)
        Plots.plot!(figure,uvlm[:,1],uvlm[:,j+1]; label="UVLM",color=:red,linestyle=:dash)
        if j != 2
            t,y = experiment[name]
            Plots.plot!(figure,t,y; label="Experiment",color=:black,linestyle=:dot)
        end
        path = joinpath(directory,name*".png")
        Plots.savefig(figure,path)
        push!(paths,path)
    end
    return paths
end

function run_pazy_s0_matching_airspeed_sweep(;
    test_name="ID1008_v2",run_part=:full,mesh=:nominal,duration=nothing,
    time_step=4e-4,native_time_step=1e-4,chordwise_panels=10,spanwise_panels=20,
    wake_length_chords=5.0,progress_frequency=1000,make_plots=true,
    coupling_maximum_iterations=100,
    output_directory=joinpath(@__DIR__,"output","S0_matching_airspeed_sweep"))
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
    rod = (; mesh,beamWingtipRod=true,nElementsWingtipRod=16)
    nSteps = ceil(Int,duration/time_step)
    dt = duration/nSteps
    speeds = speed.(range(t0,tEnd;length=nSteps+1))
    peakSpeed = maximum(speeds)
    aero = (; density=1.225,chordwise_panels,spanwise_panels,symmetric_wing=true,
        maximum_wake_rows=max(1,ceil(Int,wake_length_chords*chord/(minimum(speeds)*dt))),
        core_radius=1e-3,wake_shedding_fraction=0.1,aerodynamic_interaction=true)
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
        run_pazy_wing_uvlm(; rod...,aero...,newton...,airspeed=peakSpeed,
            angle_of_attack=pitch(t0),angle_of_attack_profile=t->pitch(t0+t),
            airspeed_profile=t->speed(t0+t),initial_equilibrium=trim,accepted_step_callback=observe,
            sideslip=0.0,duration,time_step_chords=dt*peakSpeed/chord,settling_time=0.0,
            initial_airspeed_fraction=1.0,airspeed_ramp_duration=0.0,
            structural_integration=:gen_alpha,newton_always_update_jacobian=true,
            perturbation_amplitude=0.0,perturbation_duration=0.1,save_uvlm_history=false,
            uvlm_save_frequency=1,animation_frames=2,save_animation_history=false,
            save_structural_history=false,save_aerodynamic_load_history=false,
            coupling_maximum_iterations)
        lastAccepted[] == size(uvlm,1) &&
            isapprox(uvlm[end,1],tEnd;atol=dt/100,rtol=0) || error("UVLM did not finish the selected record")
    catch
        partial = joinpath(directory,"uvlm_partial.csv")
        writedlm(partial,vcat(header,uvlm[1:lastAccepted[],:]),',')
        println(stderr,"Accepted UVLM samples saved through t=$(uvlm[lastAccepted[],1]) s in $partial")
        rethrow()
    end
    writedlm(joinpath(directory,"uvlm.csv"),vcat(header,uvlm),',')
    native = s0_native_history(bounds,pitch,speed,span,gauge,native_time_step,rod)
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

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2 && ARGS[1] == "--plot-only"
        plot_pazy_s0_matching_airspeed_sweep(ARGS[2])
    else
        run_pazy_s0_matching_airspeed_sweep(; test_name=get(ARGS,1,"ID1008_v2"),
            run_part=Symbol(get(ARGS,2,"full")),mesh=Symbol(get(ARGS,3,"nominal")))
    end
end
