# Chang twin-propeller flutter study in three stages: time step, core radius, airspeed sweep.
# Run from the repository root with
# julia --threads=4 --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_twin_flutter_study.jl
using LinearAlgebra, Statistics, Dates

include(joinpath(@__DIR__,"..","..","..","examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl"))
using .ChangAeroelastic
using .ChangAeroelastic: export_chang_organized_history

# Stage to run: :timestep, :core or :sweep; nothing lists the cases of each stage.
stage = nothing

# Set these after reviewing the timestep and core results.
const AZIMUTH_STEP_DEG = 5
const CORE_RADIUS_M = 0.0024625
const AZIMUTH_LEVELS_DEG = (5.0,2.5,1.25)
const CORE_LEVELS_M = (0.001970,0.0024625,0.002758)
const SPEEDS_MPS = 74.0:2.0:90.0
const RPM_WINDMILLING = 1208.0
const RPM_THRUSTING = 1313.0
const ETA_OUTBOARD = 0.83
const WAKE_REVOLUTIONS_WING = 1.0
const INTERACTIONS = (false,true)
const OPERATING_CONDITIONS = (:windmilling,:thrusting)
const TIMESTEP_CASES = ((:BD,0.42,:windmilling,false,83.0),(:BF,0.18,:thrusting,true,77.0))
const CORE_CASE = (:BD,0.42,:windmilling,false)
const CORE_SPEEDS_MPS = (81.0,83.0,85.0)
const FIT_WINDOWS_S = ((1.6,3.8),(2.0,3.8))

const STATIONS = ((:BF,0.18),(:BE,0.28),(:BD,0.42))
# Pairs are BW1/BW2 in m/s. Figure-only thrusting values are left blank.
const PAPER_SPEEDS = Dict(
    (:BF,:windmilling,false)=>(80.67,83.48), (:BF,:windmilling,true)=>(78.93,81.69),
    (:BE,:windmilling,false)=>(81.18,83.76), (:BE,:windmilling,true)=>(79.34,82.12),
    (:BD,:windmilling,false)=>(81.92,84.06), (:BD,:windmilling,true)=>(79.66,82.08),
    (:BF,:thrusting,false)=>(76.87,80.33), (:BF,:thrusting,true)=>(75.68,78.92)
)

# Shared simulation settings. The stage supplies speed, RPM, inboard station,
# aerodynamic interaction, azimuth step and core through the study settings above.
function twin_study_defaults()
    # 1. Wing geometry and mesh. Spanwise panels also set the beam element count.
    wing = (
        root_chord_m=1.8,
        tip_chord_m=1.8,
        span_m=7.5,
        symmetric=false,
        spanwise_panels=30,
        chordwise_panels=10
    )

    # 2. Propeller geometry and mesh. RPM is referenced to trim_speed_mps.
    propeller = (
        radius_m=1.15,
        chord_m=0.197,
        blades=4,
        radial_panels=10,
        chordwise_panels=10,
        trim_speed_mps=65.0,
        collective_pitch_offset_deg=0.0
    )

    # 3. Flow, duration and load formulation. Propeller 2 is outboard.
    simulation = (
        air_density_kgpm3=1.225,
        angle_of_attack_deg=3.0,
        sideslip_deg=0.0,
        end_time_s=4.0,
        near_field_force_model=:imperial,
        propeller_moment_projection=:exact_virtual_work,
        impulse_propeller_indices=[2]
    )

    # 4. Load geometry and fallback core law, used when the stage radius is nothing.
    aerodynamic = (
        segment_core_factor=1e-2,
        chord_core_factor=3e-2,
        elastic_axis_fraction=0.30,
        hub_load_arm_factor=0.5
    )

    # 5. Retained wake. With automatic row counts, wake age stays fixed as
    # the azimuth step changes. Integers here override the respective row count.
    # Set WAKE_REVOLUTIONS_WING=nothing to use wing_rows_per_chord_panel.
    wake = (
        maximum_rows_wing=nothing,
        maximum_rows_propeller=nothing,
        retained_revolutions_propeller=1.0,
        wing_rows_per_chord_panel=5
    )

    # 6. Trim baseline and pitch impulse. Use nothing for revolution-based timing.
    excitation = (
        trim_revolutions=2.0,
        trim_average_revolutions=1.0,
        impulse_start_s=nothing,
        impulse_duration_s=0.2,
        impulse_magnitude_nm=1200.0
    )

    # 7. Structural time integration and stop limits.
    integration = (
        time_integrator=:newmark_beta,
        newmark_alpha=0.05,
        rho_inf=1.0,
        state_norm_limit=1e3,
        propeller_angle_limit_deg=Inf
    )

    # 8. Aerodynamic and structural coupling.
    coupling = (
        scheme=:loose_explicit,
        maximum_iterations=10,
        state_tolerance=1e-5,
        load_tolerance=1e-2,
        equilibrium_tolerance=1e-10,
        coupled_equilibrium_tolerance=1e-4,
        relaxation=1.0,
        verbose=false
    )

    # 9. Output root and optional case-label prefix, plots and animation.
    output = (
        directory=joinpath("output","twin_propeller","twin_flutter_study"),
        label=nothing,
        plot_results=false,
        plot_time_limit_s=5.0,
        animate_wake=false,
        animation_stride=5,
        animation_fps=15,
        animation_axis_limits=((-3.0,5.0),(0.0,8.0),(-4.0,4.0)),
        animation_tick_spacing_m=1.0
    )

    # 10. Structural damping and pylon/rotor properties.
    structural = (
        propeller_damping_ratio=0.0,
        stiffness_damping_ratio=0.0,
        damping_reference_frequency_hz=nothing,
        pitch_frequency_hz=7.97,
        yaw_frequency_hz=7.97,
        pitch_stiffness_nm_per_rad=19220.0,
        yaw_stiffness_nm_per_rad=18916.0,
        twist_frequency_hz=12.73,
        twist_stiffness_nm_per_rad=16835.0,
        pylon_length_m=5.6 * 0.3048,
        pylon_mass_per_length_kgpm=0.0506 * 14.5939029372064 / 0.3048,
        blade_mass_kg=1.44
    )

    return (; wing,propeller,simulation,aerodynamic,wake,excitation,integration,coupling,output,structural)
end

function study_cases(stage)
    if stage == :timestep
        return [(placement,eta,condition,interaction,V,step,CORE_RADIUS_M)
            for (placement,eta,condition,interaction,V) in TIMESTEP_CASES
            for step in AZIMUTH_LEVELS_DEG]
    elseif stage == :core
        return [(CORE_CASE...,V,AZIMUTH_STEP_DEG,radius)
            for radius in CORE_LEVELS_M for V in CORE_SPEEDS_MPS]
    elseif stage == :sweep
        return [(placement,eta,condition,interaction,V,AZIMUTH_STEP_DEG,CORE_RADIUS_M)
            for (placement,eta) in STATIONS for condition in OPERATING_CONDITIONS
            for interaction in INTERACTIONS for V in SPEEDS_MPS]
    end
    error("Choose timestep, core, or sweep")
end

function case_configuration(case,directory)
    placement,eta,condition,interaction,V,step,radius = case
    defaults = twin_study_defaults()
    rpm = condition == :windmilling ? RPM_WINDMILLING : RPM_THRUSTING
    wakeRows = isnothing(WAKE_REVOLUTIONS_WING) ? nothing : ceil(Int,360 * WAKE_REVOLUTIONS_WING / step)
    wingRows = isnothing(defaults.wake.maximum_rows_wing) ? wakeRows : defaults.wake.maximum_rows_wing
    label = join((placement,condition,interaction,V,step,radius),"_")
    if !isnothing(defaults.output.label)
        label = string(defaults.output.label,"_",label)
    end
    settings = merge(defaults,(
        propeller=merge(defaults.propeller,(attachment_eta=[eta,ETA_OUTBOARD],rotation_rpm=rpm)),
        simulation=merge(defaults.simulation,(freestream_speed_mps=V,
            azimuth_step_deg=step,interaction_on=interaction)),
        aerodynamic=merge(defaults.aerodynamic,(core_radius_m=radius,)),
        wake=merge(defaults.wake,(maximum_rows_wing=wingRows,)),
        output=merge(defaults.output,(directory=directory,label=label))))
    return load_chang_configuration(settings)
end

# Fit shared modal frequencies and growth rates to the four pylon-relative
# pitch/yaw channels. Eliminate the linear amplitudes by least squares.
function fit_whirl_modes(t,angles,window)
    rows = findall(time -> window[1] <= time <= window[2],t)
    stride = max(1,round(Int,0.005 / (t[2]-t[1])))
    rows = rows[1:stride:end]
    length(rows) > 20 || error("Insufficient response in fit window")
    tFit = t[rows] .- sum(window)/2
    y = angles[rows,:]
    scale = std(y;dims=1)
    all(>(0),scale) || error("A pylon response channel has zero variance")
    y = y ./ scale

    function residual(z)
        f1,g1,f2,g2 = z
        e1,e2 = exp.(g1 .* tFit),exp.(g2 .* tFit)
        X = hcat(ones(length(tFit)),e1 .* cos.(2π*f1 .* tFit),e1 .* sin.(2π*f1 .* tFit),
            e2 .* cos.(2π*f2 .* tFit),e2 .* sin.(2π*f2 .* tFit))
        C = X \ y
        return norm(y-X*C)/sqrt(length(y)),C .* scale
    end

    bestError = Inf
    bestParameters = zeros(4)
    for f in 2.8:0.25:5.8
        z = [4.0,-0.5,f,-0.5]
        fitError = first(residual(z))
        for increments in ((0.08,0.25),(0.025,0.08),(0.006,0.02),(0.001,0.004))
            for iteration in 1:60
                previousError = fitError
                for j in eachindex(z), direction in (-1,1)
                    trial = copy(z)
                    trial[j] += direction * increments[isodd(j) ? 1 : 2]
                    2.0 <= trial[1] <= 7.0 && 2.0 <= trial[3] <= 7.0 || continue
                    abs(trial[1]-trial[3]) >= 0.015 || continue
                    abs(trial[2]) <= 6 && abs(trial[4]) <= 6 || continue
                    trialError = first(residual(trial))
                    if trialError < fitError
                        z,fitError = trial,trialError
                    end
                end
                fitError < previousError || break
            end
        end
        if fitError < bestError
            bestParameters,bestError = z,fitError
        end
    end

    _,C = residual(bestParameters)
    # Compare the modal pitch/yaw amplitudes in their original units.
    participation = [log(norm(C[rows,1:2])/norm(C[rows,3:4])) for rows in (2:3,4:5)]
    inboard = argmax(participation)
    outboard = 3-inboard
    return (growth=bestParameters[[2*inboard,2*outboard]],
        frequency=bestParameters[[2*inboard-1,2*outboard-1]],
        participation=participation[[inboard,outboard]],error=bestError)
end

function write_crossings(directory,results)
    groups = unique([row.key for row in results])
    open(joinpath(directory,"crossings.csv"),"w") do io
        println(io,"placement,condition,interaction,step_deg,core_m,mode,lower_mps,upper_mps,flutter_mps,frequency_hz,paper_mps")
        for key in groups
            rows = sort(filter(row -> row.key == key,results);by=row -> row.V)
            reference = get(PAPER_SPEEDS,key[1:3],("",""))
            for i in 1:2
                # Only interpolate between adjacent resolved points with a sign change.
                j = findfirst(j -> rows[j].resolved && rows[j+1].resolved &&
                    rows[j].fit.growth[i] <= 0 < rows[j+1].fit.growth[i],1:length(rows)-1)
                crossing = if isnothing(j)
                    ("","","","")
                else
                    a,b = rows[j],rows[j+1]
                    fraction = -a.fit.growth[i]/(b.fit.growth[i]-a.fit.growth[i])
                    (a.V,b.V,a.V+fraction*(b.V-a.V),
                        a.fit.frequency[i]+fraction*(b.fit.frequency[i]-a.fit.frequency[i]))
                end
                println(io,join((key...,"BW$i",crossing...,reference[i]),","))
            end
        end
    end
end

function report_timestep(results)
    for step in AZIMUTH_LEVELS_DEG[1:end-1]
        agreement = all(TIMESTEP_CASES) do pilot
            placement,_,condition,interaction,V = pilot
            rows = sort(filter(row -> row.key[1:3] == (placement,condition,interaction) && row.V == V && row.key[4] <= step,results);
                by=row -> row.key[4])
            length(rows) >= 2 && all(row -> row.resolved &&
                maximum(abs,row.fit.growth-rows[1].fit.growth) <= 0.02 &&
                maximum(abs,1 .- row.fit.frequency ./ rows[1].fit.frequency) <= 0.01,rows)
        end
        if agreement
            println("Azimuth-step candidate at the pilot speeds: ",step," deg")
            return
        end
    end
    println("No step passed the pilot comparison. Review modes.csv and refine the step range.")
end

function run_twin_flutter_study(stage)
    if isnothing(stage)
        for stage in (:timestep,:core,:sweep)
            println(stage,"  ",length(study_cases(stage))," cases")
        end
        return
    end

    cases = study_cases(stage)
    directory = joinpath(abspath(joinpath(@__DIR__,"..",twin_study_defaults().output.directory)),
        string(stage,"_",Dates.format(now(),"yyyymmdd_HHMMSS")))
    mkpath(directory)
    results = []
    open(joinpath(directory,"modes.csv"),"w") do io
        println(io,"placement,eta_inboard,condition,interaction,speed_mps,step_deg,core_m,window_start_s,window_end_s,bw1_growth,bw2_growth,bw1_hz,bw2_hz,bw1_log_in_out,bw2_log_in_out,fit_error,resolved,pulse_peak_deg")
        for case in cases
            config = case_configuration(case,directory)
            println("Running ",config.output.label)
            run = solve!(create_ChangProblem(config))
            export_chang_organized_history(run; history_label=run.config.output.label * "_history")
            (; time,propeller_pitch,propeller_yaw) = run.results
            angles = hcat(propeller_pitch[1],propeller_yaw[1],propeller_pitch[2],propeller_yaw[2])
            pulseEnd = config.excitation.impulse_start_s + config.excitation.impulse_duration_s
            pulsePeak = rad2deg(maximum(abs,propeller_pitch[2][time .<= pulseEnd]))
            if last(time) < maximum(last,FIT_WINDOWS_S)
                println("Response ended before the fit windows. Recording unresolved modes.")
                missingFit = (growth=[NaN,NaN],frequency=[NaN,NaN],
                    participation=[NaN,NaN],error=NaN)
                fits = fill(missingFit,length(FIT_WINDOWS_S))
            else
                fits = [fit_whirl_modes(time,angles,window) for window in FIT_WINDOWS_S]
            end
            resolved = all(fit -> fit.participation[1] > 0 > fit.participation[2] &&
                fit.error <= 0.05,fits) &&
                maximum(abs,fits[1].growth-fits[2].growth) <= 0.02 &&
                maximum(abs,1 .- fits[1].frequency ./ fits[2].frequency) <= 0.01
            for (window,fit) in zip(FIT_WINDOWS_S,fits)
                println(io,join((case...,window...,fit.growth...,fit.frequency...,
                    fit.participation...,fit.error,resolved,pulsePeak),","))
            end
            flush(io)
            placement,_,condition,interaction,V,step,radius = case
            push!(results,(key=(placement,condition,interaction,step,radius),V,fit=last(fits),resolved))
            stage == :timestep || write_crossings(directory,results)
        end
    end
    stage == :timestep && report_timestep(results)
    println("Results written to ",directory)
end

run_twin_flutter_study(stage)
