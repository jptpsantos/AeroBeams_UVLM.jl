# Replay wind-tunnel run 5209 with both S10 tip-rod representations.
if !isdefined(@__MODULE__,:run_pazy_wing_uvlm_static)
    include(joinpath(@__DIR__,"..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMStatic.jl"))
end
using DelimitedFiles: writedlm
using JLD2: load, jldsave
import LinearInterpolations
import Plots
using Statistics: mean, median

const S10_SWEEP_CHANNELS = (
    :time_s,:airspeed_mps,:tip_oop_pct,:tip_twist_deg,:tip_aoa_deg,
    :root_le_ue,:root_te_ue,:g10_le_ue,:g10_te_ue)

function s10_sweep_strain(midpoint,x2)
    return 1e6 * (midpoint.γ[1] - midpoint.κ[2] * 1.125e-3 - midpoint.κ[3] * x2)
end

function s10_sweep_row(t,speed,root,gauge,tip,span,twist,aoa)
    return (t,speed,-100 * tip.u2[1] / span,twist,aoa,
        s10_sweep_strain(root,0.025),s10_sweep_strain(root,-0.025),
        s10_sweep_strain(gauge,0.025),s10_sweep_strain(gauge,-0.025))
end

function s10_sweep_uvlm_angle(aerodynamic,speed,pitch; moving=true)
    system = aerodynamic.state.system
    panels = system.surfaces[1]
    j = size(panels,2)
    i = clamp(ceil(Int,0.75 * size(panels,1)),1,size(panels,1))
    normal = UVLM.normal(panels[i,j])
    grid = system.grids[1]
    chord = normalize(grid[:,end,j] - grid[:,1,j])
    velocity = UVLM.freestream_velocity(speed,sin(pitch),cos(pitch),0.0,1.0)
    if moving
        velocity += system.Vcp[1][i,j]
    end
    return rad2deg(atan(dot(velocity,normal),dot(velocity,chord)))
end

function s10_sweep_native(profile,t0,duration,nSteps,span,pitch,rodOptions,nativeOptions)
    settings = merge((; aeroSolver=AeroBeams.Indicial(),tipLossType=:VLM_tan_fixed,
        μWing=0.0,μRod=0.0),nativeOptions)
    steadyModel,nWing = AeroBeams.create_Pazy(; rodOptions...,settings...,
        pitchAngle=pitch,airspeed=profile(0.0))
    steady = AeroBeams.create_SteadyProblem(; model=steadyModel)
    AeroBeams.solve!(steady)
    steady.systemSolver.loadStepState.convergedFinalSolution ||
        error("AeroBeams trim failed for rod settings $rodOptions")
    model,_ = AeroBeams.create_Pazy(; rodOptions...,settings...,pitchAngle=pitch,
        airspeed=t -> profile(t - t0),tipLossFunctionIsAirspeedDependent=true)
    solver = settings.aeroSolver isa AeroBeams.DynamicStallSolver ?
        AeroBeams.create_NewtonRaphson(absTol=1e-7,displayStatus=false) :
        AeroBeams.create_NLsolver(method=:newton,linesearch=false,displayStatus=false)
    problem = AeroBeams.create_DynamicProblem(; model,systemSolver=solver,
        integrationMethod=AeroBeams.GeneralizedAlpha(ρ∞=0.9),
        timeVector=collect(range(t0,t0+duration; length=nSteps+1)),
        x0=steady.systemArrays.x,trackingFrequency=2)
    AeroBeams.solve!(problem)
    sol = problem.solutionHistory
    sol.index == length(sol.t) + 1 ||
        error("AeroBeams sweep stopped after its last saved sample at t=$(sol.t[sol.index-1]) s")
    history = zeros(length(sol.t),length(S10_SWEEP_CHANNELS))
    for i in eachindex(sol.t)
        state = sol.states[i]
        history[i,:] .= s10_sweep_row(sol.t[i],profile(sol.t[i]-t0),
            state[1].midpoint,state[9].midpoint,state[nWing].nodal,span,
            AeroBeams.twist_angle(state[nWing].nodal.p2_b),
            rad2deg(sol.aeroVariables[i][nWing].unsteadyKin.αₑ))
    end
    return history
end

function s10_sweep_uvlm(profile,t0,duration,nSteps,span,chord,pitch,rodOptions,
    aeroOptions,staticOptions,dynamicOptions,progress_frequency,output)
    dt = duration / nSteps
    initialSpeed = profile(0.0)
    peakSpeed = maximum(profile(i * dt) for i in 0:nSteps)
    trim = run_pazy_wing_uvlm_static(; rodOptions...,aeroOptions...,staticOptions...,
        airspeed=initialSpeed,angle_of_attack=pitch,time_step_chords=dt * initialSpeed / chord,
        progress_frequency)
    trim.converged || error("UVLM trim failed: $(trim.termination_reason)")
    history = zeros(nSteps+1,length(S10_SWEEP_CHANNELS))
    lastAccepted = Ref(0)
    function observe(i,t,structure,aerodynamic)
        model = structure.model
        wing = model.beams[1].elements
        speed = profile(t)
        aoa = s10_sweep_uvlm_angle(aerodynamic,speed,pitch; moving=i>1)
        history[i,:] .= s10_sweep_row(t0+t,speed,
            wing[1].state.midpoint,wing[9].state.midpoint,wing[end].state.nodal,
            span,wingtip_twist_degrees(model),aoa)
        lastAccepted[] = i
    end
    observe(1,0.0,trim.structural_problem,trim.aerodynamic_problem)
    try
        solve!(create_PazyUVLMProblem(; rodOptions...,aeroOptions...,dynamicOptions...,
            airspeed=peakSpeed,angle_of_attack=pitch,sideslip=0.0,airspeed_profile=profile,
            initial_equilibrium=trim,accepted_step_callback=observe,duration,
            time_step_chords=dt * peakSpeed / chord,initial_airspeed_fraction=1.0,
            airspeed_ramp_duration=0.0,settling_time=0.0,
            save_uvlm_history=false,uvlm_save_frequency=1,
            animation_frames=2,save_animation_history=false,save_structural_history=false,
            save_aerodynamic_load_history=false,progress_frequency)).results
    catch
        partial = joinpath(output,"uvlm_partial.csv")
        header = permutedims(string.(collect(S10_SWEEP_CHANNELS)))
        writedlm(partial,vcat(header,history[1:lastAccepted[],:]),',')
        println(stderr,"Last accepted sample at tunnel t=$(history[lastAccepted[],1]) s. Partial history: $partial")
        rethrow()
    end
    return history
end

function plot_pazy_s10_matching_airspeed_sweep(results_file; preview_directory=nothing)
    saved = load(results_file)
    output = dirname(results_file)
    data,span = saved["experiment"],saved["semispan"]
    native,uvlm = saved["native"],saved["uvlm"]
    t = data["t"]
    Plots.gr()
    title = "ID $(data["id"]), Λ=10, θ=$(data["aoa"]), $(data["tip_weight_config"])"
    colors = Plots.cgrad(:rainbow,3,categorical=true)
    style = (; tickfont=Plots.font(10),guidefont=Plots.font(16),legendfontsize=8,
        left_margin=5Plots.mm,bottom_margin=5Plots.mm,right_margin=5Plots.mm)
    function save_figure(p,name)
        Plots.savefig(p,joinpath(output,name * ".pdf"))
        if !isnothing(preview_directory)
            mkpath(preview_directory)
            Plots.savefig(p,joinpath(preview_directory,name * ".png"))
        end
    end
    function trace(column,label,ylabel,experiment=nothing; airspeed=false)
        p = Plots.plot(uvlm[:,1],uvlm[:,column]; style...,title,label,xlabel="Time [s]",
            ylabel,xlims=extrema(t),lw=2,c=colors[1],alpha=0.5)
        if !isnothing(native)
            Plots.plot!(p,native[:,1],native[:,column]; label="AeroBeams",lw=2,c=colors[3],alpha=0.5)
        end
        if !isnothing(experiment)
            Plots.plot!(p,experiment...; label="Revivo & Raveh (2025)",lw=2,c=colors[2],alpha=0.5)
        end
        if airspeed
            Plots.plot!(Plots.twinx(p),uvlm[:,1],uvlm[:,2]; style...,c=:black,lw=2,label=false,
                ylabel="Airspeed [m/s]",xlims=extrema(t))
        end
        return p
    end
    airspeed = Plots.plot(t,data["V"]; style...,title,label="Measured",xlabel="Time [s]",
        ylabel="Airspeed [m/s]",xlims=extrema(t),c=:blue,lw=2,alpha=0.5)
    Plots.plot!(airspeed,uvlm[:,1],uvlm[:,2]; label="Applied",c=:black,lw=2)
    save_figure(airspeed,"airspeed")
    for (column,filename,ylabel,experiment) in (
        (3,"tip_oop","Tip OOP [% semispan]",(data["t_cam"],0.1 .* data["tip_disp"][:,3] ./ span)),
        (4,"tip_twist","Tip twist [deg]",(data["t_cam"],data["twist"])),
        (5,"tip_aoa","Tip angle of attack [deg]",nothing),
        (6,"root_le","Near-root LE [με]",(t,data["strain_LE_root"])),
        (7,"root_te","Near-root TE [με]",(t,data["strain_TE_root"])),
        (8,"g10_le","G10 LE [με]",(t,data["strain_LE_g10"])),
        (9,"g10_te","G10 TE [με]",(t,data["strain_TE_g10"])))
        p = trace(column,column == 5 ? "UVLM kinematic" : "UVLM",ylabel,experiment; airspeed=column==9)
        save_figure(p,filename)
    end
    experimentEnd = searchsortedlast(t,uvlm[end,1])
    records = [("UVLM",uvlm[:,1],uvlm[:,9])]
    if experimentEnd >= 2
        push!(records,("Experiment",t[1:experimentEnd],data["strain_TE_g10"][1:experimentEnd]))
    end
    if !isnothing(native)
        insert!(records,2,("AeroBeams",native[:,1],native[:,9]))
    end
    psd = Plots.plot(; style...,title=title * ", g10",xlabel="Frequency [Hz]",
        ylabel="Strain PSD [με²/Hz] in dB",xlims=(0,100),ylims=(-40,80))
    spectra = []
    metrics = []
    psdEnd = minimum(last(times) for (_,times,_) in records)
    for (label,times,strain) in records
        dt = times[2] - times[1]
        # Match the native plotting script's FFT windows and raw STFT power.
        # UVLM uses the nearest power-of-two window to the native simulation's
        # 3.2768 s window, which gives 8192 samples at the default UVLM timestep.
        window = label == "Experiment" ? 2^12 : label == "AeroBeams" ? 2^14 :
            2^max(1,round(Int,log2(2^14 * 2e-4 / dt)))
        if 2 <= window <= length(times)
            f,elapsed,db = AeroBeams.spectrogram(times,strain; window)
            push!(spectra,Plots.heatmap(elapsed .+ first(times) .- first(t),f,
                db; style...,title=label,xlabel="Time [s]",ylims=(0,100),c=:rainbow,
                ylabel="Frequency [Hz]",colorbar_title="Power [dB]",aspect_ratio=:auto))
        end
        subset = findall(time -> 50 <= time <= psdEnd,times)
        dominant = missing
        if length(subset) >= 2
            f,_,power = AeroBeams.get_FFT_and_PSD(times[subset],strain[subset])
            # The mean strain is the DC bin. Show the oscillatory spectrum
            # with the native reference colors retained for AeroBeams and experiment.
            color = label == "UVLM" ? :blue : label == "AeroBeams" ? colors[1] : colors[2]
            lineStyle = label == "UVLM" ? :dash : :solid
            Plots.plot!(psd,view(f,2:length(f)),10 .* log10.(view(power,2:length(power)));
                label,c=color,lw=2,ls=lineStyle)
            band = findall(freq -> 3.75 <= freq <= 100,f)
            if !isempty(band)
                dominant = f[band[argmax(power[band])]]
            end
        end
        # Use nonoverlapping one-second blocks and require two successive exceedances.
        amplitude = Float64[]
        blockTime = Float64[]
        for start in first(times):1.0:(last(times)-1.0)
            samples = searchsortedfirst(times,start):searchsortedfirst(times,start+1)-1
            signal = view(strain,samples)
            push!(amplitude,(maximum(signal)-minimum(signal))/2)
            push!(blockTime,start)
        end
        pre = findall(<(39.0),blockTime)
        onset = missing
        onsetSpeed = missing
        preMean = missing
        if !isempty(pre)
            preMean = mean(strain[times .< 39.0])
            threshold = 3 * maximum(amplitude[pre])
            firstOnset = findfirst(i -> blockTime[i] >= 39 &&
                min(amplitude[i],amplitude[i+1]) > threshold,1:length(amplitude)-1)
            if !isnothing(firstOnset)
                onset = blockTime[firstOnset]
                onsetSpeed = LinearInterpolations.interpolate(uvlm[:,1],uvlm[:,2],
                    clamp(onset,uvlm[1,1],uvlm[end,1]))
            end
        end
        plateau = amplitude[52 .<= blockTime .<= 68]
        finalRamp = amplitude[72 .<= blockTime .<= 81]
        push!(metrics,(label,onset,onsetSpeed,preMean,isempty(plateau) ? missing : median(plateau),
            isempty(finalRamp) ? missing : median(finalRamp),dominant))
    end
    if !isempty(spectra)
        save_figure(Plots.plot(spectra...; layout=(1,length(spectra)),
            left_margin=10Plots.mm,bottom_margin=10Plots.mm,right_margin=7Plots.mm,
            plot_title=title * ", g10",size=(460 * length(spectra),470),dpi=120),"g10_te_spectrogram")
    end
    if psdEnd > 50
        save_figure(psd,"g10_te_psd")
    end
    writedlm(joinpath(output,"g10_te_metrics.csv"),
        vcat(["source" "onset_block_s" "applied_airspeed_at_onset_mps" "mean_before_39s_ue" "median_plateau_half_range_ue" "median_final_ramp_half_range_ue" "dominant_psd_frequency_hz"],
            permutedims(hcat(collect.(metrics)...))),',')
    return output
end

"""Run both ID 5209 rod cases. Set duration for a short verification run.

For the 10×20 UVLM grid, the default 0.4 ms timestep and 1 mm vortex core
allow the initial free wake to settle at the specified load and circulation tolerances.
The coupled structural step uses BDF2 to damp unresolved high-frequency motion
and AeroBeams Newton with line search. If the
transient fails, `uvlm_partial.csv` contains the accepted samples.
The UVLM angle is the local kinematic incidence (freestream plus panel
motion). AeroBeams reports its indicial circulatory effective angle.
`native_options` overrides the provisional indicial reference settings.
Use `native_options=(; aeroSolver=AeroBeams.BLi())` for the solver selected
by the current S10MatchingAirspeedSweep.jl. UVLM uses the coupled example's
zero-gravity structure. The native reference retains AeroBeams' default gravity.
"""
function run_pazy_s10_matching_airspeed_sweep(;
    rods=(:inertia,:beam),duration=nothing,time_step=4e-4,native_time_step=1e-4,
    chordwise_panels=10,spanwise_panels=20,wake_length_chords=5.0,
    density=1.225,core_radius=1e-3,progress_frequency=1000,
    run_native=true,make_plots=true,native_options=(;),static_options=(;),dynamic_options=(;),
    output_directory=joinpath(@__DIR__,"output","S10_matching_airspeed_sweep"))
    data = load(joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS10","ID_5209.jld2"))
    times = data["t"]
    t0 = first(times)
    fullDuration = last(times) - t0
    duration = isnothing(duration) ? fullDuration : duration
    0 < duration <= fullDuration || throw(ArgumentError("duration must be within the ID 5209 record"))
    0 < time_step < 0.005 && native_time_step > 0 ||
        throw(ArgumentError("use a positive UVLM timestep below 5 ms for the 100 Hz band"))
    smoothed = AeroBeams.moving_average(data["V"],2000)
    profile(t) = LinearInterpolations.interpolate(times,smoothed,clamp(t0+t,t0,last(times)))
    sweepAngle = deg2rad(10.0)
    pitch = deg2rad(data["aoa"])
    _,span,chord,_ = AeroBeams.geometrical_properties_Pazy(; mesh=:nominal,Λ=sweepAngle)
    steps = max(1,ceil(Int,duration/time_step))
    nativeSteps = 2 * max(1,ceil(Int,duration/(2 * native_time_step)))
    maximum_wake_rows = ceil(Int,wake_length_chords * chord / (minimum(smoothed) * duration/steps))
    aeroOptions = (; density,chordwise_panels,spanwise_panels,maximum_wake_rows,core_radius,
        symmetric_wing=true,wake_shedding_fraction=0.1,aerodynamic_interaction=true)
    staticOptions = merge((; maximum_aerodynamic_time=0.20,minimum_aerodynamic_time=0.05,
        aerodynamic_window_time=0.01,aerodynamic_force_tolerance=1e-4,
        aerodynamic_circulation_tolerance=1e-4,maximum_static_iterations=100,
        static_relaxation=0.3,geometry_tolerance=1e-5,load_tolerance=1e-4,
        consecutive_equilibrium_iterations=2,newton_maximum_iterations=50,
        newton_absolute_tolerance=1e-8,newton_relative_tolerance=1e-8,
        newton_display_iterations=false),static_options)
    dynamicOptions = merge((; perturbation_amplitude=0.0,perturbation_duration=0.1,
        newton_maximum_iterations=100,newton_absolute_tolerance=1e-5,newton_relative_tolerance=1e-5,
        newton_display_iterations=false,newton_always_update_jacobian=true,
        structural_integration=:bdf2,coupling_scheme=:strong,
        coupling_maximum_iterations=60,coupling_relaxation=0.5,
        coupling_geometry_tolerance=1e-4,coupling_load_tolerance=1e-4),dynamic_options)
    outputs = Dict{Symbol,String}()
    for rod in rods
        rod in (:inertia,:beam) || throw(ArgumentError("unknown rod model $rod"))
        rodOptions = (; mesh=:nominal,sweepAngle,tipMassConfig=:LE,
            beamWingtipRod=rod==:beam,nElementsWingtipRod=16,tipRodInertiaCorrection=rod==:inertia)
        output = joinpath(output_directory,String(rod))
        mkpath(output)
        # Use the native line-search solver for large changes in the trial loads.
        solver = AeroBeams.create_NLsolver(method=:newton,linesearch=true,
            ftol=dynamicOptions.newton_absolute_tolerance,maxIter=dynamicOptions.newton_maximum_iterations,
            trackLoadSteps=false,displayStatus=dynamicOptions.newton_display_iterations)
        caseDynamicOptions = merge((; structural_solver=solver),dynamicOptions)
        uvlm = s10_sweep_uvlm(profile,t0,duration,steps,span,chord,pitch,rodOptions,
            aeroOptions,staticOptions,caseDynamicOptions,progress_frequency,output)
        header = permutedims(string.(collect(S10_SWEEP_CHANNELS)))
        writedlm(joinpath(output,"uvlm.csv"),vcat(header,uvlm),',')
        native = if run_native
            history = s10_sweep_native(profile,t0,duration,nativeSteps,span,pitch,rodOptions,native_options)
            writedlm(joinpath(output,"aerobeams.csv"),vcat(header,history),',')
            history
        end
        path = joinpath(output,"results.jld2")
        settings = (; rodOptions,aeroOptions,staticOptions,dynamicOptions,native_options,
            pitch,uvlm_dt=duration/steps,native_dt=duration/nativeSteps)
        jldsave(path; uvlm,native,experiment=data,semispan=span,settings)
        make_plots && plot_pazy_s10_matching_airspeed_sweep(path)
        outputs[rod] = path
    end
    return outputs
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_pazy_s10_matching_airspeed_sweep()
end
