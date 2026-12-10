# General wing-propeller aeroelastic response.
# For the editable Bohnisch setup, use run_bohnisch_aeroelastic.jl.

import Pkg
projectDirectory = normpath(joinpath(@__DIR__,"..",".."))
if Base.active_project() != joinpath(projectDirectory,"Project.toml")
    Pkg.activate(projectDirectory)
end

include(joinpath(@__DIR__,"src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic
using WingPropellerUVLM: propeller_angular_speed

function wing_propeller_case_defaults()
    # 1. Reference configuration
    configuration = :bohnisch # :xu, :bohnisch, or :chang

    # 2. Wing structural and aerodynamic discretization
    wing = (;
        structural_elements=20,
        spanwise_panels=20,
        chordwise_panels=5,
        # `nothing` retains the Xu/Bohnisch reference stiffness multiplier.
        inactive_stiffness_multiplier=nothing
    )

    # 3. Propeller discretization, installation, and operating parameter
    propeller = (;
        radial_panels=5,
        chordwise_panels=5,
        # Root=0 and tip=1. `nothing` retains the reference station.
        # Direct attachment node = round(eta*structural_elements)+1.
        attachment_eta=nothing,
        # Bohnisch: fixed RPM and variable beta75.
        # Chang/Xu: constant advance ratio. `nothing` retains case values.
        rpm=nothing,
        advance_ratio=nothing,
        beta75_deg=nothing
    )

    # 4. Flow condition and simulation time
    simulation = (;
        # `nothing` retains the corresponding reference-case value.
        freestream_speed_mps=nothing,
        air_density_kgpm3=nothing,
        angle_of_attack_deg=nothing,
        sideslip_deg=nothing,
        # Unless time_step_s is provided, dt follows the fastest rotor.
        azimuth_step_deg=5.0,
        time_step_s=nothing,
        end_time_s=0.001,# Short smoke run; increase for response studies.
        interaction_on=true
    )

    # 5. Aerodynamic finite core
    aerodynamic = (;
        # A numeric value selects a fixed radius in metres. `nothing` uses
        # max(segment_core_factor*segment_length, chord_core_factor*chord).
        core_radius_m=nothing,
        segment_core_factor=0.05,
        chord_core_factor=0.02
    )

    # 6. Retained wake length
    wake = (;
        retained_revolutions=1.0,
        maximum_rows_wing=nothing,
        maximum_rows_propeller=nothing
    )

    # 7. Structural time integration
    integration = (;
        time_integrator=:newmark_beta,# or :generalized_alpha
        newmark_alpha=0.05,
        generalized_alpha_rho_infinity=1.0
    )

    # 8. Partitioned aeroelastic coupling
    coupling = (;
        scheme=:loose_explicit,# or :implicit_predictor_corrector
        maximum_iterations=10,
        state_tolerance=1.0e-5,
        load_tolerance=1.0e-2,
        equilibrium_tolerance=1.0e-10,
        coupled_equilibrium_tolerance=1.0e-5,
        relaxation=0.5
    )

    return (;
        configuration,
        wing,
        propeller,
        simulation,
        aerodynamic,
        wake,
        integration,
        coupling
    )
end

# Omit unset keywords so physical defaults live in the case constructors.
case_overrides(options) = (key => value for (key,value) in pairs(options) if !isnothing(value))

function run_wing_propeller_case(config=wing_propeller_case_defaults())
    mesh = (;
        element_count=config.wing.structural_elements,
        wing_spanwise_panels=config.wing.spanwise_panels,
        wing_chordwise_panels=config.wing.chordwise_panels,
        propeller_radial_panels=config.propeller.radial_panels,
        propeller_chordwise_panels=config.propeller.chordwise_panels
    )

    propeller = config.propeller
    eta = propeller.attachment_eta
    case = if config.configuration == :chang
        create_Chang(; mesh...,case_overrides((;
            propeller_attachment_eta=eta,
            propeller_advance_ratio=propeller.advance_ratio
        ))...)
    elseif config.configuration == :xu
        create_Xu(; mesh...,case_overrides((;
            propeller_attachment_eta=eta isa Real || isnothing(eta) ? eta : only(eta),
            inactive_stiffness_multiplier=config.wing.inactive_stiffness_multiplier,
            propeller_advance_ratio=propeller.advance_ratio,
            propeller_beta75_deg=propeller.beta75_deg
        ))...)
    elseif config.configuration == :bohnisch
        defaults = bohnisch_case_defaults()
        physical = merge(defaults,(;
            wing=merge(defaults.wing,config.wing),
            propeller=merge(defaults.propeller,propeller),
            simulation=merge(defaults.simulation,(; case_overrides(config.simulation)...)),
            structural=merge(defaults.structural,get(config,:structural,(;)))))
        trimCondition = isnothing(propeller.beta75_deg) ? get(propeller,:trim_condition,nothing) : nothing
        create_Bohnisch(physical; mesh...,trim_condition=trimCondition,case_overrides((;
            propeller_attachment_eta=eta isa Real || isnothing(eta) ? eta : only(eta),
            inactive_stiffness_multiplier=config.wing.inactive_stiffness_multiplier,
            propeller_rpm=propeller.rpm,
            propeller_beta75_deg=propeller.beta75_deg,
            tractor=get(propeller,:tractor,true)
        ))...)
    else
        throw(ArgumentError("configuration must be :xu, :bohnisch, or :chang"))
    end

    simulation = config.simulation
    operating_condition = merge(
        case.operating_condition,
        (;
            freestream_speed=something(
                simulation.freestream_speed_mps,
                case.operating_condition.freestream_speed
            ),
            air_density=something(
                simulation.air_density_kgpm3,
                case.operating_condition.air_density
            ),
            angle_of_attack=isnothing(simulation.angle_of_attack_deg) ?
                            case.operating_condition.angle_of_attack : deg2rad(simulation.angle_of_attack_deg),
            sideslip=isnothing(simulation.sideslip_deg) ?
                     case.operating_condition.sideslip : deg2rad(simulation.sideslip_deg)
        )
    )
    solver_options = (;
        time_integrator=config.integration.time_integrator,
        newmark_alpha=config.integration.newmark_alpha,
        generalized_alpha_rho_infinity=
        config.integration.generalized_alpha_rho_infinity,
        coupling_scheme=config.coupling.scheme,
        coupling_maximum_iterations=config.coupling.maximum_iterations,
        coupling_state_tolerance=config.coupling.state_tolerance,
        coupling_load_tolerance=config.coupling.load_tolerance,
        coupling_equilibrium_tolerance=config.coupling.equilibrium_tolerance,
        coupling_coupled_equilibrium_tolerance=
        config.coupling.coupled_equilibrium_tolerance,
        coupling_relaxation=config.coupling.relaxation
    )
    case = case_at_airspeed(merge(case,(; operating_condition,solver_options)),
        operating_condition.freestream_speed)
    trim = get(case,:trim,nothing)

    azimuthStep = Float64(simulation.azimuth_step_deg)
    endTime = Float64(simulation.end_time_s)
    isfinite(azimuthStep) && azimuthStep > 0 || throw(ArgumentError(
        "simulation.azimuth_step_deg must be finite and positive"
    ))
    maximumAngularSpeed = maximum(
        rotor -> abs(propeller_angular_speed(rotor,operating_condition)),case.propellers; init=0.0
    )
    time_step = isnothing(simulation.time_step_s) ?
                deg2rad(azimuthStep) / maximumAngularSpeed : Float64(simulation.time_step_s)
    all(isfinite,(endTime,time_step)) && endTime > 0 && time_step > 0 ||
        throw(ArgumentError(
            "simulation end time and time step must be positive"
        ))
    time = collect(0:floor(Int,endTime / time_step)) .* time_step
    if length(time) == 1 || last(time) < endTime - 10eps(endTime)
        push!(time,endTime)
    else
        time[end] = endTime
    end
    time_steps = diff(time)

    core_radius = config.aerodynamic.core_radius_m
    segmentCoreFactor = something(config.aerodynamic.segment_core_factor,
        isnothing(trim) ? 0.05 : 0.5)
    finite_core =
        isnothing(core_radius) ?
        (chord,segment) -> max(
            segmentCoreFactor * segment,
            config.aerodynamic.chord_core_factor * chord
        ) :
        (chord,segment) -> Float64(core_radius)

    wakeAzimuthStep = isnothing(simulation.time_step_s) || iszero(maximumAngularSpeed) ?
                      azimuthStep : rad2deg(maximumAngularSpeed * time_step)
    defaultWakeRows = max(1,ceil(Int,config.wake.retained_revolutions * 360 / wakeAzimuthStep))
    maximum_wake_rows_wing = something(
        config.wake.maximum_rows_wing,
        isnothing(trim) ? defaultWakeRows : 5 * case.aerodynamic.chordwise_panels
    )
    maximum_wake_rows_propeller = something(
        config.wake.maximum_rows_propeller,
        isnothing(trim) ? defaultWakeRows : 36
    )

    println("Running $(config.configuration) with direct attachment nodes ",
        getproperty.(case.propellers,:attachment_node))
    if !isnothing(trim)
        println("$(trim.condition) trim at $(operating_condition.freestream_speed) m/s: ",
            "beta75 = $(only(case.propellers).beta75_deg) deg")
    end
    results = solve!(create_WingPropellerProblem(
        case;
        time,
        time_steps,
        interaction=simulation.interaction_on,
        finite_core,
        maximum_wake_rows_wing,
        maximum_wake_rows_propeller
    )).results
    return (; config,case,time,time_steps,results)
end

# Run directly with optional case, airspeed in m/s, Bohnisch trim, and duration in s.
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    config = wing_propeller_case_defaults()
    if !isempty(ARGS)
        length(ARGS) <= 4 || error(
            "Usage: run_case.jl [case] [airspeed_mps] [trim_condition] [duration_s]"
        )
        config = merge(config,(; configuration=Symbol(ARGS[1])))
    end
    if length(ARGS) >= 2
        simulation = merge(config.simulation,(; freestream_speed_mps=parse(Float64,ARGS[2])))
        config = merge(config,(; simulation))
    end
    if length(ARGS) >= 3
        config.configuration == :bohnisch || error("Trim selection is available for Bohnisch")
        propeller = merge(config.propeller,(; trim_condition=Symbol(ARGS[3])))
        config = merge(config,(; propeller))
    end
    if length(ARGS) == 4
        simulation = merge(config.simulation,(; end_time_s=parse(Float64,ARGS[4])))
        config = merge(config,(; simulation))
    end
    case_run = run_wing_propeller_case(config)
    results = case_run.results
end
