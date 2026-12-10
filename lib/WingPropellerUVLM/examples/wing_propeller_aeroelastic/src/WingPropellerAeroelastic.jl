module WingPropellerAeroelastic

using LinearAlgebra
using StaticArrays
using WingPropellerUVLM
import WingPropellerUVLM: solve!

export chang_case_defaults,xu_case_defaults,bohnisch_case_defaults
export create_Chang,create_Xu,create_Bohnisch,case_at_airspeed
export reference_parameters,set_parameters,create_case
export build_structural_model,build_uvlm_system,make_uvlm_aerodynamic_coupling
export run_time_domain_analysis,WingPropellerProblem,create_WingPropellerProblem,solve!

"""Flow condition of a case, from the simulation section of its settings."""
operating_condition_from(parameters) = (;
    freestream_speed=parameters.simulation.freestream_speed_mps,
    air_density=parameters.simulation.air_density_kgpm3,
    angle_of_attack=deg2rad(parameters.simulation.angle_of_attack_deg),
    sideslip=deg2rad(parameters.simulation.sideslip_deg)
)

"""Structural integration and coupling options of a case, from its settings."""
solver_options_from(parameters) = (;
    time_integrator=parameters.integration.time_integrator,
    newmark_alpha=parameters.integration.newmark_alpha,
    generalized_alpha_rho_infinity=parameters.integration.generalized_alpha_rho_infinity,
    coupling_scheme=parameters.coupling.scheme,
    coupling_maximum_iterations=parameters.coupling.maximum_iterations,
    coupling_state_tolerance=parameters.coupling.state_tolerance,
    coupling_load_tolerance=parameters.coupling.load_tolerance,
    coupling_equilibrium_tolerance=parameters.coupling.equilibrium_tolerance,
    coupling_coupled_equilibrium_tolerance=parameters.coupling.coupled_equilibrium_tolerance,
    coupling_relaxation=parameters.coupling.relaxation
)

include(joinpath(@__DIR__,"..","cases","chang_case.jl"))
include(joinpath(@__DIR__,"..","cases","xu_case.jl"))
include(joinpath(@__DIR__,"..","cases","bohnisch_case.jl"))
include(joinpath(@__DIR__,"general_uvlm_coupling.jl"))

"Return an optional solver setting while preserving compact legacy case files."
solver_option(options,name::Symbol,default) =
    hasproperty(options,name) ? getproperty(options,name) : default

"""Build the common structural matrices for any physical case definition."""
build_structural_model(case) = assemble_wing_propeller_structure(
    case.wing,
    case.propellers,
    case.operating_condition
)

"""
    build_uvlm_system(case; time_steps, ...)

Construct the unchanged UVLM backend from the same physical case used by the
structural solver. Each attachment node defines the span station. Case-specific
pivot and hub offsets are expressed in the undeformed local UVLM frame.
"""
function build_uvlm_system(
    case;
    time_steps=[1.0e-3],
    finite_core=(chord,segment) -> max(1.0e-3chord,1.0e-3segment),
    maximum_wake_rows_wing::Integer=36,
    maximum_wake_rows_propeller=36,
    verbose::Bool=false
)
    isempty(time_steps) && throw(ArgumentError("time_steps must not be empty"))
    wing = case.wing
    geometry = wing.geometry
    aero = case.aerodynamic
    propellers = case.propellers
    operating = case.operating_condition
    span_nodes = collect(Float64,wing.span_nodes)
    span = last(span_nodes) - first(span_nodes)
    span_fraction = (span_nodes .- first(span_nodes)) ./ span
    chord = geometry.root_chord .+
            (geometry.tip_chord - geometry.root_chord) .* span_fraction
    xle_distribution = geometry.xle_root .+
                       (geometry.xle_tip - geometry.xle_root) .* span_fraction
    area = span * (geometry.root_chord + geometry.tip_chord) / 2
    reference_chord = (geometry.root_chord + geometry.tip_chord) / 2
    reference = Reference(
        area,
        reference_chord,
        span,
        SVector(
            geometry.xle_root + geometry.elastic_axis_fraction * geometry.root_chord,
            first(span_nodes),
            0.0
        ),
        operating.freestream_speed,
        operating.air_density
    )
    freestream = Freestream(
        operating.freestream_speed,
        operating.angle_of_attack,
        operating.sideslip,
        SVector(0.0,0.0,0.0)
    )
    return initialize_wing_propeller_uvlm_system(
        xle=[geometry.xle_root,geometry.xle_tip],
        yle=[first(span_nodes),last(span_nodes)],
        zle=[0.0,0.0],
        chord_geo=[geometry.root_chord,geometry.tip_chord],
        theta_geo=[0.0,0.0],
        phi_geo=[0.0,0.0],
        ns_wing=aero.spanwise_panels,
        nc_wing=aero.chordwise_panels,
        mirror_wing=hasproperty(aero,:mirror) ? aero.mirror : false,
        spacing_s_wing=Uniform(),
        spacing_c_wing=Uniform(),
        R_prop=[propeller.radius for propeller in propellers],
        root_radius_prop=[get(propeller,:root_radius,0.0) for propeller in propellers],
        c_prop=[propeller.blade_chord for propeller in propellers],
        ns_prop=[propeller.radial_panels for propeller in propellers],
        nc_prop=[propeller.chordwise_panels for propeller in propellers],
        blade_twists_prop=[propeller.blade_twists for propeller in propellers],
        Nb_prop=[propeller.blades for propeller in propellers],
        Npropellers=length(propellers),
        span_nodes=span_nodes,
        prop_attach_nodes=[propeller.attachment_node for propeller in propellers],
        chord=chord,
        xle_distribution=xle_distribution,
        ref=reference,
        symmetric_wing=aero.symmetric,
        fs=freestream,
        dt=collect(Float64,time_steps),
        nnodes=length(span_nodes),
        prop_pivot_offset_from_ea_A=get(aero,:pivot_offset,SVector(0.0,0.0,0.0)),
        hub_center_prop_A=get(aero,:hub_offset,SVector(0.0,0.0,0.0)),
        fcore=finite_core,
        elastic_axis_fraction=geometry.elastic_axis_fraction,
        maximum_wake_rows_wing=maximum_wake_rows_wing,
        maximum_wake_rows_propeller=maximum_wake_rows_propeller,
        verbose=verbose
    )
end

"""
    run_time_domain_analysis(case; aerodynamic_load, time, time_steps, ...)

Run the common structural time integration/coupling machinery for a case. The
caller supplies the aerodynamic load callback and wake transaction because the
validated UVLM backend owns that mutable state. Configuration names never enter
the integration path.
"""
function run_time_domain_analysis(
    case;
    aerodynamic_load,
    time,
    time_steps,
    initial_displacement=nothing,
    initial_velocity=nothing,
    external_load=nothing,
    begin_step=(step,state,time) -> nothing,
    commit_step=(step,state,time,time_step) -> nothing
)
    structural = build_structural_model(case)
    stateCount = length(time)
    length(time_steps) == stateCount - 1 || throw(DimensionMismatch(
        "time_steps must contain one fewer entry than time"
    ))
    displacement =
        isnothing(initial_displacement) ? zeros(structural.ndof_free) :
        collect(Float64,initial_displacement)
    velocity = isnothing(initial_velocity) ? zeros(structural.ndof_free) :
               collect(Float64,initial_velocity)
    acceleration =
        structural.M \ (
            zeros(structural.ndof_free) .- structural.C * velocity .-
            structural.K * displacement
        )
    displacement_history = [copy(displacement)]
    velocity_history = [copy(velocity)]
    acceleration_history = [copy(acceleration)]
    previousLoad = zeros(structural.ndof_free)
    solver_options = case.solver_options
    parameters = structural_integration_parameters(
        solver_options.time_integrator;
        newmark_alpha=solver_option(solver_options,:newmark_alpha,0.05),
        generalized_alpha_rho_infinity=solver_option(
            solver_options,
            :generalized_alpha_rho_infinity,
            1.0
        )
    )
    coupling_scheme = validate_aeroelastic_coupling_scheme(
        solver_options.coupling_scheme
    )
    coupling = PartitionedCouplingOptions(
        maximum_iterations=solver_option(
            solver_options,
            :coupling_maximum_iterations,
            10
        ),
        state_tolerance=solver_option(
            solver_options,
            :coupling_state_tolerance,
            1.0e-5
        ),
        load_tolerance=solver_option(
            solver_options,
            :coupling_load_tolerance,
            1.0e-2
        ),
        equilibrium_tolerance=solver_option(
            solver_options,
            :coupling_equilibrium_tolerance,
            1.0e-10
        ),
        coupled_equilibrium_tolerance=solver_option(
            solver_options,
            :coupling_coupled_equilibrium_tolerance,
            1.0e-5
        ),
        relaxation=solver_option(solver_options,:coupling_relaxation,0.5)
    )

    effective_system = nothing
    previousTimeStep = nothing
    for step in eachindex(time_steps)
        if isnothing(effective_system) || time_steps[step] != previousTimeStep
            effective_system = WingPropellerUVLM.structural_effective_system(
                solver_options.time_integrator,structural.M,structural.C,structural.K,
                time_steps[step],parameters)
            previousTimeStep = time_steps[step]
        end
        begin_step(step,displacement,time[step])
        load_n = isnothing(external_load) ? zeros(structural.ndof_free) :
                 external_load(time[step],displacement)
        load_np1 = isnothing(external_load) ? zeros(structural.ndof_free) :
                   external_load(time[step+1],displacement)
        load_at_state = state -> aerodynamic_load(state,step,time[step+1])
        solution = if coupling_scheme == :loose_explicit
            currentLoad = load_at_state(displacement)
            loose_explicit_aeroelastic_step(
                solver_options.time_integrator,
                structural.M,
                structural.C,
                structural.K,
                displacement,
                velocity,
                acceleration,
                currentLoad,
                previousLoad,
                load_np1,
                load_n,
                time_steps[step],
                parameters;
                options=coupling,
                effective_system
            )
        else
            partitioned_aeroelastic_step(
                solver_options.time_integrator,
                structural.M,
                structural.C,
                structural.K,
                displacement,
                velocity,
                acceleration,
                previousLoad,
                load_np1,
                load_n,
                time_steps[step],
                parameters,
                load_at_state;
                options=coupling,
                effective_system
            )
        end
        displacement = solution.displacement
        velocity = solution.velocity
        acceleration = solution.acceleration
        previousLoad = solution.trial_load
        commit_step(step,displacement,time[step+1],time_steps[step])
        push!(displacement_history,copy(displacement))
        push!(velocity_history,copy(velocity))
        push!(acceleration_history,copy(acceleration))
    end
    return (;
        structural,
        displacement_history,
        velocity_history,
        acceleration_history,
        integration_parameters=parameters,
        coupling_options=coupling
    )
end

"""One wing-propeller case with its UVLM coupling: built by `create_WingPropellerProblem`, filled by `solve!`."""
mutable struct WingPropellerProblem
    case
    time
    time_steps
    structural
    uvlm
    aerodynamic
    options
    results
end

"""
    create_WingPropellerProblem(case; time, time_steps, interaction=true,
        finite_core, maximum_wake_rows_wing, maximum_wake_rows_propeller, kwargs...)

Build the structural model, the UVLM system and the aerodynamic coupling of a
case from `create_Xu`, `create_Bohnisch` or `create_Chang`. Remaining keywords
(initial state, external load) are passed to the time integration. Call
`solve!(problem)`; afterwards `problem.results` holds the response histories.
"""
function create_WingPropellerProblem(
    case;
    time,
    time_steps,
    interaction::Bool=true,
    finite_core=get(case,:trim,nothing) === nothing ?
        ((chord,segment) -> max(1.0e-3chord,1.0e-3segment)) :
        ((chord,segment) -> max(0.5segment,0.02chord)),
    maximum_wake_rows_wing::Integer=get(case,:trim,nothing) === nothing ?
        36 : 5 * case.aerodynamic.chordwise_panels,
    maximum_wake_rows_propeller=36,
    kwargs...
)
    case = case_at_airspeed(case,case.operating_condition.freestream_speed)
    structural = build_structural_model(case)
    uvlm = build_uvlm_system(
        case;
        time_steps,
        finite_core,
        maximum_wake_rows_wing,
        maximum_wake_rows_propeller
    )
    aerodynamic = make_uvlm_aerodynamic_coupling(
        case,
        structural,
        uvlm,
        time_steps;
        interaction,
        finite_core
    )
    return WingPropellerProblem(case,time,time_steps,structural,uvlm,aerodynamic,
        (; kwargs...),nothing)
end

"""
    create_WingPropellerProblem(case,parameters)

Build the problem of a case from the settings it was created with
(`xu_case_defaults()`, `bohnisch_case_defaults()` or `chang_case_defaults()`):
the time grid, aerodynamic finite core, wake length and interaction.
"""
function create_WingPropellerProblem(case,parameters::NamedTuple)
    simulation = parameters.simulation
    # Time step: the fastest rotor turns azimuth_step_deg per step
    maximumAngularSpeed = maximum(
        rotor -> abs(WingPropellerUVLM.propeller_angular_speed(rotor,case.operating_condition)),
        case.propellers)
    Δt = deg2rad(Float64(simulation.azimuth_step_deg)) / maximumAngularSpeed
    endTime = Float64(simulation.end_time_s)
    isfinite(Δt) && Δt > 0 && endTime > 0 ||
        throw(ArgumentError("azimuth_step_deg and end_time_s must be positive"))
    time = collect(0:floor(Int,endTime / Δt)) .* Δt
    if length(time) == 1 || last(time) < endTime - 10eps(endTime)
        push!(time,endTime)
    else
        time[end] = endTime
    end

    # Finite core radius: fixed, or from the local segment length and chord
    (; core_radius_m,segment_core_factor,chord_core_factor) = parameters.aerodynamic
    finite_core = isnothing(core_radius_m) ?
        (chord,segment) -> max(segment_core_factor * segment,chord_core_factor * chord) :
        (chord,segment) -> Float64(core_radius_m)

    # Wake length, one row per time step: wing_chords mean wing chords convected
    # at the freestream speed, and propeller_revolutions of the fastest rotor
    geometry = case.wing.geometry
    meanChord = (geometry.root_chord + geometry.tip_chord) / 2
    maximum_wake_rows_wing = max(1,ceil(Int,
        parameters.wake.wing_chords * meanChord / (case.operating_condition.freestream_speed * Δt)))
    maximum_wake_rows_propeller = max(1,ceil(Int,
        parameters.wake.propeller_revolutions * 360 / simulation.azimuth_step_deg))

    return create_WingPropellerProblem(case;
        time,
        time_steps=diff(time),
        interaction=simulation.interaction_on,
        finite_core,
        maximum_wake_rows_wing,
        maximum_wake_rows_propeller)
end

"""Settings that were given, without the ones left as `nothing`."""
given(settings) = (; (key => value for (key,value) in pairs(settings) if !isnothing(value))...)

"""Reference settings of case `name` (`:xu`, `:bohnisch` or `:chang`), from its case file."""
function reference_parameters(name::Symbol)
    name == :xu && return xu_case_defaults()
    name == :bohnisch && return bohnisch_case_defaults()
    name == :chang && return chang_case_defaults()
    throw(ArgumentError("case must be :xu, :bohnisch or :chang"))
end

"""
    set_parameters(parameters; simulation, aerodynamic, wake, integration, coupling)

Replace the settings of `parameters` given in each section; `nothing` keeps the
reference value. A given finite-core factor selects the factor law.
"""
function set_parameters(parameters;
    simulation=(;),aerodynamic=(;),wake=(;),integration=(;),coupling=(;))
    aerodynamic = given(aerodynamic)
    if !haskey(aerodynamic,:core_radius_m) &&
       (haskey(aerodynamic,:segment_core_factor) || haskey(aerodynamic,:chord_core_factor))
        aerodynamic = merge(aerodynamic,(; core_radius_m=nothing))
    end
    return merge(parameters,(;
        simulation=merge(parameters.simulation,given(simulation)),
        aerodynamic=merge(parameters.aerodynamic,aerodynamic),
        wake=merge(parameters.wake,given(wake)),
        integration=merge(parameters.integration,given(integration)),
        coupling=merge(parameters.coupling,given(coupling))))
end

"""
    create_case(name, parameters; mesh, attachment and rotor keywords...)

Build case `name` from `parameters`. Keywords left as `nothing` keep the
reference values. The rotor keyword must match the speed law of the case:
`propeller_rpm` (Bohnisch, fixed RPM) or `propeller_advance_ratio` (Xu and
Chang, constant advance ratio). `operating_condition` (`:windmilling` or
`:thrusting`) selects the Bohnisch trim pitch or the Chang trim RPM; Xu has
only the windmilling law. A given Bohnisch `propeller_beta75_deg` runs at that
fixed pitch unless an `operating_condition` is also given.
"""
function create_case(name::Symbol,parameters; keywords...)
    keywords = given(keywords)
    rotorKeywords = (; xu=(:propeller_advance_ratio,:propeller_beta75_deg),
        bohnisch=(:propeller_rpm,:propeller_beta75_deg,:operating_condition),
        chang=(:propeller_advance_ratio,:operating_condition))
    if name == :xu && get(keywords,:operating_condition,:windmilling) == :windmilling
        keywords = Base.structdiff(keywords,(; operating_condition=0))
    end
    for key in (:propeller_rpm,:propeller_advance_ratio,:propeller_beta75_deg,:operating_condition)
        haskey(keywords,key) && !(key in getproperty(rotorKeywords,name)) && throw(ArgumentError(
            "$key = $(keywords[key]) does not apply to the $name case; use $(getproperty(rotorKeywords,name))"))
    end
    if name == :bohnisch
        # Trimmed pitch of the operating condition, or the fixed pitch given
        haskey(keywords,:operating_condition) && haskey(keywords,:propeller_beta75_deg) &&
            throw(ArgumentError("Bohnisch: give either operating_condition (trimmed pitch) or propeller_beta75_deg (fixed pitch)"))
        trim_condition = get(keywords,:operating_condition,
            haskey(keywords,:propeller_beta75_deg) ? nothing : parameters.propeller.trim_condition)
        keywords = merge(Base.structdiff(keywords,(; operating_condition=0)),(; trim_condition))
        return create_Bohnisch(parameters; keywords...)
    end
    name == :xu && return create_Xu(parameters; keywords...)
    return create_Chang(parameters; keywords...)
end

"""March the coupled response of `problem`; returns the problem."""
function solve!(problem::WingPropellerProblem)
    results = run_time_domain_analysis(
        problem.case;
        aerodynamic_load=problem.aerodynamic.load,
        begin_step=problem.aerodynamic.begin_step,
        commit_step=problem.aerodynamic.commit_step,
        time=problem.time,
        time_steps=problem.time_steps,
        problem.options...
    )
    problem.results = merge(results,(; uvlm=problem.uvlm,aerodynamic=problem.aerodynamic))
    return problem
end

end
