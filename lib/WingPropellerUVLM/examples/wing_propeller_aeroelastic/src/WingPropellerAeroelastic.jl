module WingPropellerAeroelastic

using LinearAlgebra
using StaticArrays
using WingPropellerUVLM
import WingPropellerUVLM: solve!

export chang_case_defaults,xu_case_defaults,bohnisch_case_defaults
export create_Chang,create_Xu,create_Bohnisch,case_at_airspeed
export reference_parameters,create_case,override_settings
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
    surface_velocity=get(parameters.coupling,:surface_velocity,:finite_difference),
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
    smooth_ramp_state(q_a,q_b,t_a,t_b,t)

Displacement, velocity and acceleration at time `t` of the ramp
`q_a + (1 - cos(pi tau)) / 2 (q_b - q_a)`, `tau = (t - t_a) / (t_b - t_a)` in
[0,1]: zero velocity at both ends. `q_b` at rest for `t_b <= t_a`.
"""
function smooth_ramp_state(q_a,q_b,t_a,t_b,t)
    Δq = q_b .- q_a
    T = t_b - t_a
    τ = T > 0 ? clamp((t - t_a) / T,0.0,1.0) : 1.0
    inside = 0 < τ < 1
    return (;
        displacement=q_a .+ ((1 - cos(π * τ)) / 2) .* Δq,
        velocity=inside ? (π / (2T) * sin(π * τ)) .* Δq : zero(Δq),
        acceleration=inside ? (π^2 / (2T^2) * cos(π * τ)) .* Δq : zero(Δq)
    )
end

"""
    run_time_domain_analysis(case; aerodynamic_load, time, time_steps, ...)

Run the common structural time integration/coupling machinery for a case. The
caller supplies the aerodynamic load callback and wake transaction because the
validated UVLM backend owns that mutable state. Configuration names never enter
the integration path.

At the start of each step `set_state_velocity(step,state_velocity)` receives
the function `state_velocity(state)`, the velocity the integrator assigns to an
end-of-step displacement `state`: its own kinematic rule from the step-`n`
state, or that state's velocity for the lagged state of `:loose_explicit`.

`perturbation = (; trim_average_start_time,start_time)` holds the structure
until `start_time`, then loads it with the aerodynamic load minus its mean over
the trim window. `static_trim = (; windows,release_time)` prescribes the
structure until `release_time`: in each window `(; average_start,average_end,
ramp_end)` the full load at the current static deflection is averaged, the
static deflection is updated to `K \\ mean load` and reached by a smooth ramp.
From `release_time` the structure is free and carries the full load.
"""
function run_time_domain_analysis(
    case;
    aerodynamic_load,
    time,
    time_steps,
    initial_displacement=nothing,
    initial_velocity=nothing,
    external_load=nothing,
    perturbation=nothing,
    static_trim=nothing,
    begin_step=(step,state,time) -> nothing,
    commit_step=(step,state,time,time_step) -> nothing,
    set_state_velocity=(step,state_velocity) -> nothing,
    verbose::Bool=false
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

    # Perturbation formulation of chang_linear_aeroelastic (perturbation =
    # (; trim_average_start_time,start_time)): no aerodynamic load on the
    # structure before start_time; the full load accepted from
    # trim_average_start_time to start_time is averaged into trim_load, and
    # afterwards the structure carries the full load minus trim_load.
    fullAerodynamicLoad = zeros(structural.ndof_free)
    trim_load = zeros(structural.ndof_free)
    trimLoadAccumulator = zeros(structural.ndof_free)
    trimSampleCount = 0
    haveTrimLoad = false
    isnothing(perturbation) || isnothing(static_trim) ||
        throw(ArgumentError("give either perturbation or static_trim"))

    # Static trim (static_trim): static deflection q_s of each window, held or
    # ramped to until release_time; afterwards the structure is free
    staticDisplacement = zeros(structural.ndof_free)
    previousStaticDisplacement = zeros(structural.ndof_free)
    rampStart,rampEnd = 0.0,0.0
    trimWindow = 1
    released = isnothing(static_trim)

    effective_system = nothing
    previousTimeStep = nothing
    # Progress report: about every 1% of the steps
    stepCount = length(time_steps)
    reportInterval = max(1,stepCount ÷ 100)
    startClock = time_ns()
    for step in eachindex(time_steps)
        if isnothing(effective_system) || time_steps[step] != previousTimeStep
            effective_system = WingPropellerUVLM.structural_effective_system(
                solver_options.time_integrator,structural.M,structural.C,structural.K,
                time_steps[step],parameters)
            previousTimeStep = time_steps[step]
        end
        # Velocity of an end-of-step displacement, from the step-n state
        state_velocity = let q_n=displacement,v_n=velocity,a_n=acceleration,dt=time_steps[step]
            state -> coupling_scheme == :loose_explicit && state == q_n ? v_n :
                WingPropellerUVLM.structural_kinematics(solver_options.time_integrator,
                    state,q_n,v_n,a_n,dt,parameters).velocity
        end
        # Static trim: the structure follows the prescribed static deflection
        trimming = !released
        prescribed = trimming ? smooth_ramp_state(previousStaticDisplacement,staticDisplacement,
            rampStart,rampEnd,time[step+1]) : nothing
        set_state_velocity(step,trimming ? (state -> prescribed.velocity) : state_velocity)
        begin_step(step,displacement,time[step])
        load_n = isnothing(external_load) ? zeros(structural.ndof_free) :
                 external_load(time[step],displacement)
        load_np1 = isnothing(external_load) ? zeros(structural.ndof_free) :
                   external_load(time[step+1],displacement)
        load_at_state = isnothing(perturbation) ?
            state -> aerodynamic_load(state,step,time[step+1]) :
            state -> begin
                fullAerodynamicLoad .= aerodynamic_load(state,step,time[step+1])
                return haveTrimLoad ? fullAerodynamicLoad .- trim_load :
                       zeros(structural.ndof_free)
            end
        solution = if trimming
            fullAerodynamicLoad .= aerodynamic_load(prescribed.displacement,step,time[step+1])
            (; prescribed...,trial_load=copy(fullAerodynamicLoad),iterations=1,converged=true)
        elseif coupling_scheme == :loose_explicit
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
                # Before the trim load the structural load is zero
                require_load_convergence=isnothing(perturbation) || haveTrimLoad,
                effective_system
            )
        end
        displacement = solution.displacement
        velocity = solution.velocity
        acceleration = solution.acceleration
        previousLoad = solution.trial_load
        if !isnothing(perturbation) && !haveTrimLoad
            acceptedTime = time[step+1]
            if acceptedTime >= perturbation.trim_average_start_time - eps(acceptedTime) &&
               acceptedTime <= perturbation.start_time + eps(acceptedTime)
                trimLoadAccumulator .+= fullAerodynamicLoad
                trimSampleCount += 1
            end
            if acceptedTime >= perturbation.start_time - eps(acceptedTime)
                trimSampleCount > 0 || error("No aerodynamic samples were available for trim averaging")
                trim_load .= trimLoadAccumulator ./ trimSampleCount
                haveTrimLoad = true
                previousLoad = zeros(structural.ndof_free)
                verbose && println("trim load: average of $trimSampleCount steps up to t = ",
                    "$(round(acceptedTime; sigdigits=4)) s; the structure is loaded from here")
            end
        end
        if trimming
            acceptedTime = time[step+1]
            if trimWindow <= length(static_trim.windows)
                window = static_trim.windows[trimWindow]
                if acceptedTime >= window.average_start - eps(acceptedTime) &&
                   acceptedTime <= window.average_end + eps(acceptedTime)
                    trimLoadAccumulator .+= fullAerodynamicLoad
                    trimSampleCount += 1
                end
                if acceptedTime >= window.average_end - eps(acceptedTime)
                    trimSampleCount > 0 || error("No aerodynamic samples were available for trim averaging")
                    # Static deflection under the mean full load, reached by a ramp
                    previousStaticDisplacement .= prescribed.displacement
                    staticDisplacement .= structural.K \ (trimLoadAccumulator ./ trimSampleCount)
                    rampStart,rampEnd = acceptedTime,window.ramp_end
                    change = norm(staticDisplacement .- previousStaticDisplacement) /
                             max(norm(staticDisplacement),floatmin())
                    verbose && println("static trim $trimWindow: mean load of $trimSampleCount steps up to t = ",
                        "$(round(acceptedTime; sigdigits=4)) s, relative change of the static deflection ",
                        "$(round(change; sigdigits=3)), ramp until t = $(round(rampEnd; sigdigits=4)) s")
                    trimLoadAccumulator .= 0
                    trimSampleCount = 0
                    trimWindow += 1
                end
            end
            if acceptedTime >= static_trim.release_time - eps(acceptedTime)
                # Release: free structure under the full load, with the
                # acceleration in equilibrium with it
                released = true
                acceleration = structural.M \ (fullAerodynamicLoad .+ load_np1 .-
                    structural.C * velocity .- structural.K * displacement)
                verbose && println("static trim: structure released at t = ",
                    "$(round(acceptedTime; sigdigits=4)) s under the full aerodynamic load")
            end
        end
        commit_step(step,displacement,time[step+1],time_steps[step])
        push!(displacement_history,copy(displacement))
        push!(velocity_history,copy(velocity))
        push!(acceleration_history,copy(acceleration))
        if verbose && (step == 1 || step % reportInterval == 0 || step == stepCount)
            elapsed = (time_ns() - startClock) / 1.0e9
            remaining = elapsed / step * (stepCount - step)
            println("step $step/$stepCount ($(round(100step / stepCount; digits=1))%), ",
                "t = $(round(time[step+1]; sigdigits=4)) s, coupling iterations $(solution.iterations)",
                solution.converged ? "" : " (not converged)",
                ", elapsed $(round(elapsed; digits=1)) s, remaining ~$(round(remaining; digits=1)) s")
            flush(stdout)
        end
    end
    return (;
        structural,
        displacement_history,
        velocity_history,
        acceleration_history,
        static_displacement=staticDisplacement,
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
        finite_core,
        surface_velocity=solver_option(case.solver_options,:surface_velocity,:finite_difference)
    )
    return WingPropellerProblem(case,time,time_steps,structural,uvlm,aerodynamic,
        (; kwargs...),nothing)
end

"""
    create_WingPropellerProblem(case,parameters)

Build the problem of a case from the settings it was created with
(`xu_case_defaults()`, `bohnisch_case_defaults()` or `chang_case_defaults()`):
the time grid, aerodynamic finite core, wake length, interaction and the
pylon pitch-moment impulse of the excitation section.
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
    wingChords = setting_for_propellers(parameters.wake.wing_chords,length(case.propellers))
    maximum_wake_rows_wing = max(1,ceil(Int,
        wingChords * meanChord / (case.operating_condition.freestream_speed * Δt)))
    maximum_wake_rows_propeller = max(1,ceil(Int,
        parameters.wake.propeller_revolutions * 360 / simulation.azimuth_step_deg))

    problem = create_WingPropellerProblem(case;
        time,
        time_steps=diff(time),
        interaction=simulation.interaction_on,
        finite_core,
        maximum_wake_rows_wing,
        maximum_wake_rows_propeller)

    # Pylon pitch-moment impulse of the excitation settings
    external_load = hasproperty(parameters,:excitation) ?
        pitch_impulse_load(parameters.excitation,problem.structural) : nothing
    isnothing(external_load) || (problem.options = merge(problem.options,(; external_load)))

    # Structural load: :total (full aerodynamic load from t = 0), :perturbation
    # (chang_linear_aeroelastic: structure held until impulse_start_s, then the
    # load minus its mean over the trim_average_revolutions before it) or
    # :trimmed_total (structure moved to its static deflection under the mean
    # full load, released at impulse_start_s under the full load)
    structuralLoad = get(simulation,:structural_load,:total)
    structuralLoad in (:total,:perturbation,:trimmed_total) ||
        throw(ArgumentError("structural_load must be :total, :perturbation or :trimmed_total"))
    revolutionPeriod = 2π / maximumAngularSpeed
    if structuralLoad == :perturbation
        start_time = Float64(parameters.excitation.impulse_start_s)
        trim_average_start_time = max(0.0,
            start_time - parameters.excitation.trim_average_revolutions * revolutionPeriod)
        problem.options = merge(problem.options,
            (; perturbation=(; trim_average_start_time,start_time)))
    elseif structuralLoad == :trimmed_total
        problem.options = merge(problem.options,
            (; static_trim=static_trim_schedule(parameters.excitation,revolutionPeriod)))
    end
    return problem
end

"""
    static_trim_schedule(excitation,revolutionPeriod)

Windows of the `:trimmed_total` structural load, ending at the release time
`excitation.impulse_start_s`. Each of the `static_deflection_updates` windows
averages the full load over `trim_average_revolutions`, then ramps the static
deflection over `deflection_ramp_revolutions`. With zero updates the wing is
held undeformed and released under the full load.
"""
function static_trim_schedule(excitation,revolutionPeriod)
    release_time = Float64(excitation.impulse_start_s)
    updateCount = Int(get(excitation,:static_deflection_updates,3))
    averageTime = excitation.trim_average_revolutions * revolutionPeriod
    rampTime = get(excitation,:deflection_ramp_revolutions,1.0) * revolutionPeriod
    updateCount >= 0 && averageTime > 0 && rampTime > 0 || throw(ArgumentError(
        "static_deflection_updates must be nonnegative, trim_average_revolutions and deflection_ramp_revolutions positive"))
    firstAverageStart = release_time - updateCount * (averageTime + rampTime)
    firstAverageStart >= 0 || throw(ArgumentError(
        "structural_load = :trimmed_total needs impulse_start_s >= $(round(release_time - firstAverageStart; sigdigits=3)) s " *
        "for $updateCount static deflection update(s) of $(excitation.trim_average_revolutions) averaged and " *
        "$(get(excitation,:deflection_ramp_revolutions,1.0)) ramp revolution(s); a later start also lets the wake develop"))
    windows = [(; average_start=firstAverageStart + (k - 1) * (averageTime + rampTime),
        average_end=firstAverageStart + (k - 1) * (averageTime + rampTime) + averageTime,
        ramp_end=firstAverageStart + k * (averageTime + rampTime)) for k in 1:updateCount]
    return (; windows,release_time)
end

"""
    setting_for_propellers(value,propellerCount)

A case-file setting for the number of propellers attached: `value.twin` for two
propellers and `value.single` otherwise when `value` is a `(single=...,twin=...)`
pair, as in the Chang case file; any other value is returned unchanged.
"""
setting_for_propellers(value,propellerCount::Integer) =
    value isa NamedTuple && haskey(value,:single) && haskey(value,:twin) ?
    (propellerCount == 2 ? value.twin : value.single) : value

"""
    pitch_impulse_load(excitation,structural)

External load `(time,displacement) -> load` of a sin^2 pitch-moment pulse on the
mount pitch DOF of each propeller in `excitation.impulse_propeller_indices` (`nothing`:
the last propeller), as in chang_linear_aeroelastic. `nothing` when the magnitude is zero.
"""
function pitch_impulse_load(excitation,structural)
    magnitude = Float64(excitation.impulse_magnitude_nm)
    iszero(magnitude) && return nothing
    propellerCount = structural.ndof_propeller_free ÷ 2
    # nothing selects the last propeller
    indices = Int.(vcat(something(excitation.impulse_propeller_indices,propellerCount)))
    !isempty(indices) && all(index -> 1 <= index <= propellerCount,indices) ||
        throw(ArgumentError("impulse_propeller_indices must name propellers 1 to $propellerCount"))
    # Each propeller has two mount DOFs (pitch, yaw) after the free wing DOFs
    pitchDOFs = [structural.ndof_wing_free + 2 * (index - 1) + 1 for index in indices]
    start_time = Float64(excitation.impulse_start_s)
    duration = Float64(setting_for_propellers(excitation.impulse_duration_s,propellerCount))
    start_time >= 0 && duration > 0 || throw(ArgumentError(
        "impulse_start_s must be nonnegative and impulse_duration_s positive"))
    return (time,_) -> smooth_hann_pulse_load(time,structural.ndof_free,pitchDOFs;
        magnitude,start_time,duration)
end

"""Reference settings of case `name` (`:xu`, `:bohnisch` or `:chang`), from its case file."""
function reference_parameters(name::Symbol)
    name == :xu && return xu_case_defaults()
    name == :bohnisch && return bohnisch_case_defaults()
    name == :chang && return chang_case_defaults()
    throw(ArgumentError("case must be :xu, :bohnisch or :chang"))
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
    keywords = given_settings(keywords)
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

"""March the coupled response of `problem`; returns the problem. `verbose=true` prints the progress."""
function solve!(problem::WingPropellerProblem; verbose::Bool=false)
    results = run_time_domain_analysis(
        problem.case;
        aerodynamic_load=problem.aerodynamic.load,
        begin_step=problem.aerodynamic.begin_step,
        commit_step=problem.aerodynamic.commit_step,
        set_state_velocity=problem.aerodynamic.set_state_velocity,
        time=problem.time,
        time_steps=problem.time_steps,
        verbose,
        problem.options...
    )
    problem.results = merge(results,(; uvlm=problem.uvlm,aerodynamic=problem.aerodynamic))
    return problem
end

end
