# Resolve all case settings once. Simulation and model functions consume the
# returned configuration and never read chang_case.jl themselves.

typed_value(::Type{Symbol},value) = Symbol(lowercase(string(value)))
typed_value(::Type{String},value) = string(value)
typed_value(::Type{T},value) where {T} = convert(T,value)

"""Convert the listed fields to their types, e.g. an airspeed written as 82 becomes 82.0."""
function typed_settings(settings::NamedTuple,types::NamedTuple)
    values = map(field -> typed_value(types[field],settings[field]),keys(types))
    return merge(settings,NamedTuple{keys(types)}(values))
end

"""Rotor angular speed at the case airspeed, preserving the specified advance ratio."""
function chang_rotor_angular_speed(config)
    prop,sim = config.propeller,config.simulation
    inflow_ratio = prop.trim_speed_mps / (prop.rotation_rpm * 2 * pi / 60) / prop.radius_m
    return sim.freestream_speed_mps / prop.radius_m / inflow_ratio
end

"""
    load_chang_configuration(settings=chang_case_defaults())

Return one complete nested NamedTuple containing the active case: the given
settings plus the derived wake rows, impulse start, output path and damping
reference frequency. Each call owns its vector settings. To change a case,
merge changes into the settings (e.g. with `override_settings`) before calling
this loader.
"""
function load_chang_configuration(settings=chang_case_defaults())
    settings = deepcopy(settings)
    wing = typed_settings(settings.wing,(; symmetric=Bool,spanwise_panels=Int,chordwise_panels=Int))
    propeller = typed_settings(settings.propeller,(; radial_panels=Int,chordwise_panels=Int,
        rotation_rpm=Float64,trim_speed_mps=Float64))
    simulation = typed_settings(settings.simulation,(; freestream_speed_mps=Float64,
        angle_of_attack_deg=Float64,sideslip_deg=Float64,azimuth_step_deg=Float64,
        end_time_s=Float64,interaction_on=Bool,near_field_force_model=Symbol,
        propeller_moment_projection=Symbol))
    isolated_wing = isempty(propeller.attachment_eta)
    if isolated_wing
        simulation = typed_settings(simulation,(; time_step_s=Float64))
    end
    aerodynamic = typed_settings(settings.aerodynamic,(; segment_core_factor=Float64,
        chord_core_factor=Float64,hub_load_arm_factor=Float64))
    if !isnothing(aerodynamic.core_radius_m)
        aerodynamic = typed_settings(aerodynamic,(; core_radius_m=Float64))
    end
    wakeSettings = typed_settings(settings.wake,(; retained_revolutions_propeller=Float64))
    isfinite(wakeSettings.retained_revolutions_propeller) &&
        wakeSettings.retained_revolutions_propeller >= 0 ||
        error("Propeller retained wake revolutions must be finite and nonnegative")
    # Wing wake rows: given directly, from rows per chordwise panel (isolated
    # wing), or from the wake length in mean wing chords
    wingRows = if !isnothing(get(wakeSettings,:maximum_rows_wing,nothing))
        wakeSettings.maximum_rows_wing
    elseif !isnothing(get(wakeSettings,:wing_rows_per_chord_panel,nothing))
        wakeSettings.wing_rows_per_chord_panel * wing.chordwise_panels
    else
        timeStep = isolated_wing ? simulation.time_step_s :
                   deg2rad(simulation.azimuth_step_deg) / abs(chang_rotor_angular_speed((; propeller,simulation)))
        meanChord = (wing.root_chord_m + wing.tip_chord_m) / 2
        wakeRows = wakeSettings.wing_chords * meanChord / (simulation.freestream_speed_mps * timeStep)
        isfinite(wakeRows) && wakeRows >= 0 || error(
            "Wing wake rows from wing_chords need a positive airspeed, time step and chord")
        max(1,ceil(Int,wakeRows))
    end
    # Propeller wake rows: given directly or from the retained revolutions
    propellerRows =
        isnothing(get(wakeSettings,:maximum_rows_propeller,nothing)) ?
        ceil(Int,360 * wakeSettings.retained_revolutions_propeller / simulation.azimuth_step_deg) :
        wakeSettings.maximum_rows_propeller
    wake = typed_settings(merge(wakeSettings,(; maximum_rows_wing=wingRows,
        maximum_rows_propeller=propellerRows)),(; maximum_rows_wing=Int,maximum_rows_propeller=Int))
    excitation = typed_settings(settings.excitation,(; trim_revolutions=Float64,
        trim_average_revolutions=Float64,impulse_duration_s=Float64,impulse_magnitude_nm=Float64))
    # Impulse start: given, or after the trim revolutions
    start = if isolated_wing || !isnothing(excitation.impulse_start_s)
        excitation.impulse_start_s
    else
        excitation.trim_revolutions * 2pi / abs(chang_rotor_angular_speed((; propeller,simulation)))
    end
    excitation = typed_settings(merge(excitation,(; impulse_start_s=start)),(; impulse_start_s=Float64))
    if isolated_wing
        excitation = typed_settings(excitation,(; trim_average_duration_s=Float64))
    end
    integration = typed_settings(settings.integration,(; time_integrator=Symbol,
        newmark_alpha=Float64,rho_inf=Float64,state_norm_limit=Float64,
        propeller_angle_limit_deg=Float64))
    coupling = typed_settings(settings.coupling,(; scheme=Symbol,maximum_iterations=Int,
        state_tolerance=Float64,load_tolerance=Float64,equilibrium_tolerance=Float64,
        coupled_equilibrium_tolerance=Float64,relaxation=Float64,verbose=Bool))
    directory =
        isabspath(settings.output.directory) ? settings.output.directory :
        joinpath(@__DIR__,"..",settings.output.directory)
    label =
        isnothing(settings.output.label) ?
        "chang_linear_$(simulation.near_field_force_model)_uvlm" : settings.output.label
    output = typed_settings(merge(settings.output,(; directory,label)),(; directory=String,
        label=String,plot_results=Bool,plot_time_limit_s=Float64,animate_wake=Bool,
        animation_stride=Int,animation_fps=Int))
    output = merge(output,(; directory=abspath(output.directory)))
    referenceFrequency =
        isnothing(settings.structural.damping_reference_frequency_hz) ?
        settings.structural.pitch_frequency_hz : settings.structural.damping_reference_frequency_hz
    structural = merge(settings.structural,(; damping_reference_frequency_hz=referenceFrequency))
    config = (; wing,propeller,simulation,aerodynamic,wake,excitation,
        integration,coupling,output,structural)
    validate_configuration(config)
    return config
end

# Validate geometry, mesh, model, and excitation settings.
function validate_configuration(config)
    wing,prop,sim = config.wing,config.propeller,config.simulation
    isolated_wing = isempty(prop.attachment_eta)
    wing.root_chord_m > 0 || error("Wing root chord must be positive")
    wing.tip_chord_m > 0 || error("Wing tip chord must be positive")
    wing.span_m > 0 || error("Wing span must be positive")
    wing.spanwise_panels > 0 || error("Wing spanwise panel count must be positive")
    wing.chordwise_panels > 0 || error("Wing chordwise panel count must be positive")

    prop.radius_m > 0 || error("Propeller radius must be positive")
    prop.chord_m > 0 || error("Propeller chord must be positive")
    prop.blades > 0 || error("Number of propeller blades must be positive")
    prop.radial_panels > 0 || error("Propeller radial panel count must be positive")
    prop.chordwise_panels > 0 || error("Propeller chordwise panel count must be positive")
    prop.rotation_rpm > 0 || error("Propeller rotation speed must be positive")
    prop.trim_speed_mps > 0 || error("Propeller trim reference speed must be positive")
    all(0.0 .<= prop.attachment_eta .<= 1.0) || error("Propeller attachment eta values must be between 0 and 1")
    length(unique(prop.attachment_eta)) == length(prop.attachment_eta) ||
        error("Propeller attachment eta values must be unique")

    sim.freestream_speed_mps > 0 || error("A positive airspeed is required for the fixed-advance-ratio time grid")
    sim.azimuth_step_deg > 0 || error("Azimuth step must be positive")
    sim.end_time_s > 0 || error("Simulation end time must be positive")
    sim.near_field_force_model in (:imperial,:legacy_imperial_segments) ||
        error("Near-field force model must be :imperial or :legacy_imperial_segments")
    sim.propeller_moment_projection in (:fixed_aero_axes,:exact_virtual_work) ||
        error(
            "Propeller moment projection must be :fixed_aero_axes or " *
            ":exact_virtual_work"
        )
    !isolated_wing && isempty(sim.impulse_propeller_indices) &&
        error("At least one impulse propeller index is required")
    all(
        (1 .<= sim.impulse_propeller_indices) .&
        (sim.impulse_propeller_indices .<= length(prop.attachment_eta))
    ) ||
        error("Impulse propeller indices must be between 1 and $(length(prop.attachment_eta))")
    length(unique(sim.impulse_propeller_indices)) ==
    length(sim.impulse_propeller_indices) ||
        error("Impulse propeller indices must be unique")
    if isolated_wing
        isfinite(sim.time_step_s) && 0 < sim.time_step_s <= sim.end_time_s ||
            error("Wing time step must be finite, positive, and no greater than the end time")
        isfinite(config.excitation.trim_average_duration_s) &&
            config.excitation.trim_average_duration_s > 0 ||
            error("Wing trim averaging duration must be finite and positive")
        config.excitation.impulse_start_s >= sim.time_step_s ||
            error("Wing impulse must start after at least one aerodynamic time step")
        config.excitation.trim_average_duration_s >= sim.time_step_s ||
            error("Wing trim averaging duration must cover at least one time step")
        0 < config.excitation.wing_impulse_eta <= 1 ||
            error("Wing impulse eta must lie in (0, 1]; the root is clamped")
        config.excitation.wing_impulse_dof in (4,5,6) ||
            error("Wing moment impulse DOF must be 4 (torsion), 5 (bending), or 6 (in-plane)")
    end
    for (label,value) in (
        ("Air density",sim.air_density_kgpm3),
        ("Trim revolutions",config.excitation.trim_revolutions),
        ("Trim averaging revolutions",config.excitation.trim_average_revolutions),
        ("Impulse duration",config.excitation.impulse_duration_s),
        ("Animation stride",config.output.animation_stride),
        ("Animation FPS",config.output.animation_fps)
    )
        isfinite(value) && value > 0 || error("$label must be finite and positive")
    end
    aero = config.aerodynamic
    if isnothing(aero.core_radius_m)
        all(x -> isfinite(x) && x >= 0,(aero.segment_core_factor,aero.chord_core_factor)) ||
            error("Finite-core factors must be finite and nonnegative")
        max(aero.segment_core_factor,aero.chord_core_factor) > 0 ||
            error("A positive finite core is required for free-wake self induction")
    else
        isfinite(aero.core_radius_m) && aero.core_radius_m > 0 ||
            error("core_radius_m must be finite and positive, or nothing to use core factors")
    end
    isfinite(aero.hub_load_arm_factor) && aero.hub_load_arm_factor >= 0 ||
        error("Hub load-arm factor must be finite and nonnegative")
    config.wake.maximum_rows_wing >= 0 || error("Wing wake rows must be nonnegative")
    config.wake.maximum_rows_propeller >= 0 || error("Propeller wake rows must be nonnegative")
    isfinite(config.wake.retained_revolutions_propeller) &&
        config.wake.retained_revolutions_propeller >= 0 ||
        error("Propeller retained wake revolutions must be finite and nonnegative")
    isfinite(config.excitation.impulse_start_s) && config.excitation.impulse_start_s >= 0 ||
        error("Impulse start time must be finite and nonnegative")
    isfinite(config.excitation.impulse_magnitude_nm) || error("Impulse magnitude must be finite")
    config.integration.state_norm_limit > 0 || error("State limit must be positive")
    config.integration.propeller_angle_limit_deg > 0 || error("Propeller-angle limit must be positive")
    validate_structural_time_integrator(config.integration.time_integrator)
    newmark_beta_parameters(config.integration.newmark_alpha)
    generalized_alpha_parameters(config.integration.rho_inf)
    validate_aeroelastic_coupling_scheme(config.coupling.scheme)
    PartitionedCouplingOptions(
        maximum_iterations=config.coupling.maximum_iterations,
        state_tolerance=config.coupling.state_tolerance,
        load_tolerance=config.coupling.load_tolerance,
        equilibrium_tolerance=config.coupling.equilibrium_tolerance,
        coupled_equilibrium_tolerance=config.coupling.coupled_equilibrium_tolerance,
        relaxation=config.coupling.relaxation
    )
    return nothing
end
