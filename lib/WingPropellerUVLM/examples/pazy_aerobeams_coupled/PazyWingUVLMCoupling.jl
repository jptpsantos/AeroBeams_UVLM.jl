using LinearAlgebra

# Load both checked-out packages from one consistent dependency graph.
const REPOSITORY_ROOT = rstrip(normpath(joinpath(@__DIR__,"..","..","..","..")),('/','\\'))
const UVLM_ROOT = rstrip(normpath(joinpath(@__DIR__,"..","..")),('/','\\'))
const COUPLED_ENVIRONMENT = rstrip(normpath(joinpath(@__DIR__,"..")),('/','\\'))
COUPLED_ENVIRONMENT in LOAD_PATH || pushfirst!(LOAD_PATH,COUPLED_ENVIRONMENT)
import AeroBeams
import AeroBeams: solve!
import WingPropellerUVLM as UVLM
include(joinpath(@__DIR__,"..","AeroBeamsCoupling.jl"))
using .AeroBeamsCoupling

# Convert AeroBeams axes to the UVLM right-handed body axes:
#   UVLM +x (downstream) = AeroBeams -y
#   UVLM +y (right span) = AeroBeams +z
#   UVLM +z (up)         = AeroBeams -x
const A_TO_UVLM = [0.0 -1.0 0.0; 0.0 0.0 1.0; -1.0 0.0 0.0]

"""Create AeroBeams' native Pazy structure with external UVLM load BCs only.

The Pazy keywords and their restrictions are those of `AeroBeams.create_Pazy`.
Incidence is imposed through UVLM's freestream; the root pitch stays zero.
Rod/link beams retain their inertia, springs and connections, without UVLM panels.
"""
function create_pazy_uvlm_structure(; mesh=:nominal,sweepAngle=0.0,
    useAePW3Matrices=false,withWingtipRod=true,
    beamWingtipRod=false,nElementsWingtipRod=12,
    tipMassConfig=:baseline,tipRodInertiaCorrection=false,
    rootTorsionCorr=nothing,sweptTipMassConfig=nothing,sweptTipMassInertiaCorrection=nothing)

    # Keep legacy keywords only where the current native model has an equivalent.
    rootTorsionCorr === true && throw(ArgumentError(
        "AeroBeams removed rootTorsionCorr; use the current Pazy stiffness data"))
    tipMassConfig = isnothing(sweptTipMassConfig) ? tipMassConfig : sweptTipMassConfig
    tipRodInertiaCorrection = isnothing(sweptTipMassInertiaCorrection) ?
        tipRodInertiaCorrection : sweptTipMassInertiaCorrection

    parameters = (; mesh,sweepAngle,useAePW3Matrices,withWingtipRod,
        beamWingtipRod,nElementsWingtipRod,
        tipMassConfig,tipRodInertiaCorrection)

    model,n_elements,span,chord,sparFraction = AeroBeams.create_Pazy(;
        parameters...,upright=true,pitchAngle=0.0,airspeed=0.0,
        gravityVector=zeros(3),hasTipCorrection=false)

    return create_pazy_uvlm_structure(
        model,n_elements,span,chord,sparFraction; parameters)
end

# Use an upright, unpitched Pazy model with the standard root clamp when a
# benchmark prescribes gravity or attached masses. The load interface consumes it.
function create_pazy_uvlm_structure(model,n_elements,span,chord,sparFraction; parameters)
    beam = model.beams[1]
    # Element's aerodynamic field is concrete in AeroBeams v1. Rebuild the
    # main wing's elements without a surface instead of assigning `nothing`
    # to an Element{AeroProperties}. Keep the beam identity for connections.
    beam.attachments.surface = nothing
    elements = AeroBeams.create_beam_elements(beam.geometry,beam.sectional,
        beam.discretization,beam.hinges,beam.attachments)
    # Attached point masses are included in the element sectional matrices.
    for (element,originalElement) in zip(elements,beam.elements)
        element.sectional = originalElement.sectional
    end
    beam.elements = elements
    boundaryConditions = copy(model.BCs) # Native root clamp comes first.
    for node = 1:n_elements+1
        push!(boundaryConditions,AeroBeams.create_BC(name="UVLM loads $node",
            beam=beam,node=node,
            conditions=Dict(type=>0.0 for type in (:F1A,:F2A,:F3A,:M1A,:M2A,:M3A))))
    end
    AeroBeams.update_model_BCs!(model; BCs=boundaryConditions)
    beamNodes = copy(beam.discretization.normalizedNodalPositions)
    return (; model,n_elements,span,chord,sparFraction,beamNodes,parameters)
end

"""One dynamic Pazy UVLM run: built by `create_PazyUVLMProblem`, filled by `solve!`."""
mutable struct PazyUVLMProblem
    setup::NamedTuple
    results::Any
end

"""Build a dynamic Pazy coupling run; `solve!(problem)` marches it and stores
the scalar responses of every accepted step in `problem.results`.

`save_structural_history` and `save_aerodynamic_load_history` default to true.
Disable them for response-only sweeps; their result arrays are then empty.
`save_animation_history` controls the separate lattice/wake frame capture.
Structural animations require structural history; load glyphs also require
nodal load history. Wake-only animations need only lattice/wake frames.

Supply `airspeed_profile(t)` for a continuous simulation with prescribed speed
changes. It replaces the startup ramp (use fraction 1 and ramp duration 0).
`airspeed` still sets the fixed timestep; use the maximum prescribed speed to
keep U*dt/chord at or below `time_step_chords`. No state is reset at speed changes.

`initial_equilibrium` may be a converged `run_pazy_wing_uvlm_static` result.
Supply `angle_of_attack_profile(t)` to prescribe the freestream angle in radians
at each timestep while continuing the same structural state and wake.
Supply `structural_solver` to override the default AeroBeams Newton–Raphson solver.
`structural_integration` accepts an AeroBeams integration method or its symbol.
Generalized‑α interpolates the accepted and trial endpoint loads to its structural stage.
Its operating point, mesh, wake capacity and timestep must match the starting
condition. The beam state and developed UVLM state are copied into a fresh run;
the supplied equilibrium is preserved. No unloaded startup solve is performed.

`accepted_step_callback(i, time, structure, aerodynamic)` observes each accepted
dynamic step, after wake commit and response extraction. The callback must not
modify either problem; it can save scalar histories and phase checkpoints.

`surface_velocity` sets the surface velocity seen by the UVLM: `:finite_difference`
differences the accepted and trial grids; `:analytic` uses the beam nodal rates at
the end of the step (`wing_velocity!`), as in SHARPy, and needs the `:newmark` or
`:gen_alpha` integrator.

Near zero response, a full-load structural residual and Newton correction below
machine epsilon also establish convergence; the absolute tolerance still applies.
This avoids a relative correction test dominated by roundoff in swept geometry.

Pazy structural keywords match `AeroBeams.create_Pazy`: `mesh`, `sweepAngle`
(radians, 0/10/20 degrees), `useAePW3Matrices`, `withWingtipRod`,
`beamWingtipRod`, `nElementsWingtipRod`, `tipMassConfig` and
`tipRodInertiaCorrection`. Legacy swept-tip keywords remain aliases;
`rootTorsionCorr=false` is accepted, while `true` has no current equivalent.
Both static and dynamic runs return these as `pazy_parameters`; equilibrium
initialization requires the same parameters.
"""
function create_PazyUVLMProblem(; airspeed,density,angle_of_attack,sideslip,
    initial_airspeed_fraction,airspeed_ramp_duration,
    duration,settling_time,chordwise_panels,spanwise_panels,symmetric_wing,
    maximum_wake_rows,core_radius,wake_shedding_fraction,aerodynamic_interaction,
    save_uvlm_history,uvlm_save_frequency,
    newton_maximum_iterations,newton_absolute_tolerance,
    newton_relative_tolerance,newton_display_iterations,
    newton_always_update_jacobian,perturbation_amplitude,
    perturbation_duration,animation_frames,progress_frequency,
    mesh=:nominal,sweepAngle=0.0,useAePW3Matrices=false,
    withWingtipRod=true,beamWingtipRod=false,
    nElementsWingtipRod=12,tipMassConfig=:baseline,
    tipRodInertiaCorrection=false,
    rootTorsionCorr=nothing,sweptTipMassConfig=nothing,sweptTipMassInertiaCorrection=nothing,
    time_step_chords=1 / chordwise_panels,
    airspeed_profile=nothing,
    angle_of_attack_profile=nothing,
    initial_equilibrium=nothing,
    structural_solver=nothing,
    structural_integration=:newmark,
    generalized_alpha_rho_inf=0.8,
    accepted_step_callback=nothing,
    animation_time_step=nothing,
    save_animation_history=true,
    save_structural_history=true,
    save_aerodynamic_load_history=true,
    coupling_scheme=:strong,
    coupling_maximum_iterations=20,coupling_relaxation=0.3,
    coupling_geometry_tolerance=1e-5,coupling_load_tolerance=1e-3,
    coupling_display_iterations=false,
    surface_velocity=:finite_difference)

    @assert airspeed > 0 && density > 0 && duration > 0
    @assert surface_velocity in (:finite_difference,:analytic) "Choose :finite_difference or :analytic surface velocity"
    @assert chordwise_panels > 0 && spanwise_panels > 0 && maximum_wake_rows > 0
    @assert isfinite(time_step_chords) && time_step_chords > 0
    @assert 0 <= settling_time < duration && perturbation_duration > 0
    @assert 0 < initial_airspeed_fraction <= 1
    @assert 0 <= airspeed_ramp_duration <= settling_time
    @assert isnothing(airspeed_profile) ||
            (initial_airspeed_fraction == 1 && iszero(airspeed_ramp_duration)) "A custom airspeed profile replaces the startup ramp"
    @assert animation_frames >= 2
    @assert isnothing(animation_time_step) || animation_time_step > 0
    @assert progress_frequency >= 1
    @assert coupling_scheme in (:loose,:strong) "Choose :loose or :strong coupling"
    @assert coupling_scheme == :loose || coupling_maximum_iterations >= 2
    @assert 0 < coupling_relaxation <= 1
    @assert coupling_geometry_tolerance > 0 && coupling_load_tolerance > 0
    @assert !symmetric_wing || iszero(sideslip) "Nonzero sideslip requires symmetric_wing=false"
    # The UVLM constructor checks the radius, shedding fraction and save frequency.
    aero_solver = UVLM.create_UVLMSolver(
        coreRadius=core_radius,wakeSheddingFraction=wake_shedding_fraction,
        interaction=aerodynamic_interaction)

    # 1. Use the native Pazy properties and keep any structural rod/link beams.
    pazy = create_pazy_uvlm_structure(; mesh,sweepAngle,useAePW3Matrices,
        withWingtipRod,beamWingtipRod,nElementsWingtipRod,
        tipMassConfig,tipRodInertiaCorrection,rootTorsionCorr,
        sweptTipMassConfig,sweptTipMassInertiaCorrection)
    (; model,n_elements,span,chord,sparFraction,beamNodes) = pazy
    projectedSpan = span * cos(sweepAngle)

    # Each column contains [Fx, Fy, Fz, Mx, My, Mz] at one beam node.
    # Copy these values into the active model's BCs before every structural solve.
    # Numeric BCs remain valid if Newton restores a deep copy of the model.
    nodal_loads = zeros(6,n_elements + 1)
    if !isnothing(initial_equilibrium)
        @assert initial_equilibrium.converged "Initial coupled static equilibrium must have converged"
        @assert hasproperty(initial_equilibrium,:pazy_parameters) && initial_equilibrium.pazy_parameters == pazy.parameters "Equilibrium and dynamic Pazy parameters must match"
        model = deepcopy(initial_equilibrium.structural_problem.model)
        @assert model.beams[1].discretization.nElements == n_elements
    end

    # 2. Choose the physical timestep independently of the aerodynamic mesh.
    # The nondimensional step is U*dt/chord = time_step_chords.
    dt = time_step_chords * chord / airspeed
    nSteps = round(Int,duration / dt)
    @assert nSteps >= 1 "Duration must include at least one timestep"
    time = collect(0:nSteps) .* dt
    airspeed_history = if isnothing(airspeed_profile)
        map(time) do t
            rampFraction = airspeed_ramp_duration == 0 ? 1.0 :
                           clamp(t / airspeed_ramp_duration,0.0,1.0)
            # Preserve the original initial sample when the ramp duration is zero.
            t == 0 && return airspeed * initial_airspeed_fraction
            smoothRamp = rampFraction^2 * (3 - 2 * rampFraction)
            airspeed * (initial_airspeed_fraction +
                        (1 - initial_airspeed_fraction) * smoothRamp)
        end
    else
        Float64[airspeed_profile(t) for t in time]
    end
    @assert all(u -> isfinite(u) && u > 0,airspeed_history) "Prescribed airspeeds must be finite and positive"
    angleHistory = isnothing(angle_of_attack_profile) ? fill(angle_of_attack,length(time)) :
                   Float64[angle_of_attack_profile(t) for t in time]
    @assert all(isfinite,angleHistory) "Prescribed angles of attack must be finite"
    if !isnothing(initial_equilibrium)
        point = initial_equilibrium.aerodynamic_problem.operatingPoint
        @assert isapprox(initial_equilibrium.dt,dt; rtol=1e-10,atol=0) "Equilibrium and dynamic timesteps must match to preserve wake spacing"
        @assert isapprox(point.airspeed,first(airspeed_history); rtol=1e-12)
        @assert point.density == density && point.angleOfAttack == first(angleHistory) && point.sideslip == sideslip "Equilibrium operating point must match the initial condition"
        @assert initial_equilibrium.aerodynamic_problem.model.symmetric == [symmetric_wing]
    end
    if isnothing(structural_solver)
        structural_solver = AeroBeams.create_NewtonRaphson(maxIter=newton_maximum_iterations,
            absTol=newton_absolute_tolerance,
            relTol=newton_relative_tolerance,
            displayStatus=newton_display_iterations,
            method=(newton_always_update_jacobian ? :Newton : :NewtonChord),
            minConvRateJacUpdate=1.2)
    end
    integrationMethod = structural_integration === :gen_alpha ?
        AeroBeams.GeneralizedAlpha(ρ∞=generalized_alpha_rho_inf) : structural_integration
    structure = AeroBeams.create_DynamicProblem(; model=model,
        timeVector=time,
        systemSolver=structural_solver,
        integrationMethod,
        x0=isnothing(initial_equilibrium) ? Float64[] : copy(initial_equilibrium.structural_problem.systemArrays.x),
        trackingTimeSteps=save_structural_history,
        trackingFrequency=1,
        displayProgress=true)
    AeroBeamsCoupling.prepare_structural_problem!(structure)
    isnothing(initial_equilibrium) && AeroBeams.solve_initial_dynamic!(structure)
    AeroBeams.reset_integration_method!(structure.integrationMethod,length(structure.systemArrays.x))
    integration = structure.integrationMethod
    hasStructuralStage = integration isa AeroBeams.GeneralizedAlpha
    stageFraction = AeroBeams.evaluation_step_fraction(integration)
    stageState = hasStructuralStage ? similar(structure.systemArrays.x) : Float64[]
    @assert surface_velocity == :finite_difference || hasproperty(integration,:γ) "Analytic surface velocity needs the :newmark or :gen_alpha integrator"
    save_structural_history && AeroBeams.save_time_step_data!(structure)

    # 3. Place uniform UVLM span stations between the original beam nodes.
    # Each row of weights has just two nonzero entries, which sum to one.
    weights = zeros(spanwise_panels + 1,n_elements + 1)
    for j = 1:spanwise_panels+1
        eta = (j - 1) / spanwise_panels
        left = min(searchsortedlast(beamNodes,eta),n_elements)
        fraction = (eta - beamNodes[left]) / (beamNodes[left+1] - beamNodes[left])
        weights[j,left] = 1 - fraction
        weights[j,left+1] = fraction
    end
    spanMap = create_SectionMap(weights)
    geometryWorkspace = (positions=zeros(3,n_elements + 1),
        beam_grid=zeros(3,chordwise_panels + 1,n_elements + 1))
    grid = zeros(3,chordwise_panels + 1,spanwise_panels + 1)
    vortex_offsets = zeros(3,chordwise_panels + 1,n_elements + 1)
    wing_geometry!(grid,vortex_offsets,structure.model,chord,sparFraction,
        chordwise_panels,spanMap,geometryWorkspace; sweepAngle)
    previous_grid,previous_offsets = copy(grid),copy(vortex_offsets)
    candidate_grid,candidateOffsets = similar(grid),similar(vortex_offsets)
    gridGuess,offsetsGuess = similar(grid),similar(vortex_offsets)
    # Analytic surface velocity: accepted nodal states with zero initial rates
    # (the start is at rest or in static equilibrium) and the vertex velocities.
    nodeHistory = (; pazy_node_parameters(structure.model)...,
        udot=zeros(3,n_elements + 1),pdot=zeros(3,n_elements + 1))
    velocity = zeros(size(grid))
    previous_velocity,candidateVelocity,velocityGuess = zeros(size(grid)),zeros(size(grid)),zeros(size(grid))
    aerodynamic_loads = similar(nodal_loads)
    finalAerodynamicLoads = similar(nodal_loads)
    previousAerodynamicLoads = similar(nodal_loads)
    acceptedWrench = zeros(size(nodal_loads))
    if !isnothing(initial_equilibrium)
        acceptedWrench .= initial_equilibrium.applied_nodal_loads
    end
    initialAirspeed = first(airspeed_history)
    reference = UVLM.Reference(projectedSpan * chord,chord,projectedSpan,zeros(3),airspeed,density)
    aerodynamicModel = UVLM.create_UVLMModel(
        surfaces=[grid],reference=reference,name="Pazy UVLM",
        symmetric=symmetric_wing,interactionGroups=[1])
    operating_point = UVLM.create_OperatingPoint(
        airspeed=initialAirspeed,density=density,angleOfAttack=first(angleHistory),
        sideslip=sideslip)
    aerodynamic = UVLM.create_UVLMDynamicProblem(
        model=aerodynamicModel,aeroSolver=aero_solver,
        operatingPoint=operating_point,timeVector=time,
        maximumWakeRows=maximum_wake_rows,trackingTimeSteps=save_uvlm_history,
        trackingFrequency=uvlm_save_frequency)
    initial_equilibrium_state = nothing
    if !isnothing(initial_equilibrium)
        source = initial_equilibrium.aerodynamic_problem.state.system
        @assert length(source.grids) == 1 && size(source.grids[1]) == size(grid) "Equilibrium UVLM mesh must match"
        @assert size(source.wakes[1]) == size(aerodynamic.state.system.wakes[1]) "Equilibrium wake capacity must match"
        @assert maximum_absolute_difference(source.grids[1],grid) / chord <= 1e-10 "Equilibrium structural and aerodynamic geometry must match"
        @assert initial_equilibrium.aerodynamic_problem.aeroSolver == aero_solver "Equilibrium UVLM solver settings must match"
        UVLM.copy_system!(aerodynamic.state.system,source)
        # Fresh problem clocks remain at zero; only physical states are seeded.
        initial_equilibrium_state = (
            structural_state=copy(structure.systemArrays.x),
            aerodynamic_snapshot=UVLM.snapshot_uvlm(aerodynamic.state.system),
            applied_nodal_loads=copy(initial_equilibrium.applied_nodal_loads),
            maximum_velocity=maximum(norm(vcat(e.state.midpoint.V,e.state.midpoint.Ω)) for e in structure.model.assemblyData.elements))
    end

    # Save the tip motion at every step and uniformly spaced wing/wake frames.
    # This is the same stride used by AeroBeams' structural animation, so frame
    # k in both GIFs represents the same physical time and deformation.
    tip_out_of_plane = zeros(length(time))
    tip_twist_degrees = zeros(length(time))
    if !isnothing(initial_equilibrium)
        tip_out_of_plane[1] = -structure.model.beams[1].elements[end].state.nodal.u2[1]
        tip_twist_degrees[1] = wingtip_twist_degrees(structure.model)
    end
    # Near-root section values (first element midpoint), retained even when
    # detailed structural histories are disabled. The driver reconstructs
    # surface gauges from these local beam section quantities.
    root_axial_strain = zeros(length(time))
    root_curvature_2 = zeros(length(time))
    root_curvature_3 = zeros(length(time))
    rootSection = structure.model.assemblyData.elements[1].state.midpoint
    root_axial_strain[1] = rootSection.γ[1]
    root_curvature_2[1] = rootSection.κ[2]
    root_curvature_3[1] = rootSection.κ[3]
    aerodynamic_nodal_load_history = zeros(6,n_elements + 1,save_aerodynamic_load_history ? length(time) : 0)
    if !isnothing(initial_equilibrium) && save_aerodynamic_load_history
        aerodynamic_nodal_load_history[:,:,1] .= initial_equilibrium.aerodynamic_nodal_loads
    end
    couplingIterationsHistory = zeros(Int,length(time))
    couplingGeometryResidualHistory = zeros(length(time))
    couplingLoadResidualHistory = zeros(length(time))
    surface_history,wake_history,animation_time = Any[],Any[],Float64[]
    if save_animation_history
        save_wing_frame!(aerodynamic,surface_history,wake_history,animation_time)
    end
    animation_stride =
        isnothing(animation_time_step) ?
        max(1,cld(nSteps + 1,animation_frames)) :
        max(1,round(Int,animation_time_step / dt))
    actualAnimationTimeStep = animation_stride * dt
    println("UVLM mesh: $chordwise_panels x $spanwise_panels panels")
    println("dt = $dt s (U*dt/chord = $time_step_chords); " *
            "final time = $(last(time)) s; steps = $nSteps")
    nominalWakeLengthChords = maximum_wake_rows * airspeed * dt / chord
    println(
        "Wake capacity: $maximum_wake_rows rows, nominal length = " *
        "$nominalWakeLengthChords chords ($(maximum_wake_rows*airspeed*dt) m)"
    )
    println("Retained wake age at capacity = $(maximum_wake_rows*dt) s")
    if isnothing(airspeed_profile)
        println(
            "Airspeed ramp: $initialAirspeed -> $airspeed m/s over " *
            "$airspeed_ramp_duration s; tip pulse starts at $settling_time s"
        )
    else
        println(
            "Prescribed airspeed: $(minimum(airspeed_history)) to " *
            "$(maximum(airspeed_history)) m/s; fixed dt; tip pulse starts at $settling_time s"
        )
    end
    if coupling_scheme == :strong
        println(
            "Coupling scheme: strong partitioned, maximum " *
            "$coupling_maximum_iterations iterations, relaxation = $coupling_relaxation"
        )
    else
        println("Coupling scheme: loose (one aerodynamic/structural pass per timestep)")
    end
    if save_animation_history
        println("Animation sampling interval = $actualAnimationTimeStep s")
    else
        println("Animation frame capture disabled")
    end

    # Everything the time loop in solve! reads.
    setup = (; acceptedWrench,actualAnimationTimeStep,aerodynamic,aerodynamic_loads,
        aerodynamic_nodal_load_history,airspeed_history,angleHistory,animation_frames,
        animation_stride,animation_time,candidateOffsets,candidate_grid,chord,
        chordwise_panels,couplingGeometryResidualHistory,couplingIterationsHistory,
        couplingLoadResidualHistory,coupling_geometry_tolerance,coupling_load_tolerance,
        coupling_maximum_iterations,coupling_relaxation,coupling_scheme,density,dt,
        finalAerodynamicLoads,geometryWorkspace,grid,gridGuess,hasStructuralStage,
        initial_equilibrium_state,integration,nSteps,nodal_loads,offsetsGuess,pazy,
        perturbation_amplitude,perturbation_duration,previousAerodynamicLoads,
        previous_grid,previous_offsets,progress_frequency,projectedSpan,
        root_axial_strain,root_curvature_2,root_curvature_3,
        save_aerodynamic_load_history,save_animation_history,save_structural_history,
        settling_time,sideslip,spanMap,sparFraction,stageFraction,stageState,structure,
        surface_history,sweepAngle,time,time_step_chords,tip_out_of_plane,
        tip_twist_degrees,vortex_offsets,wake_history,accepted_step_callback,
        coupling_display_iterations,weights,surface_velocity,nodeHistory,velocity,
        previous_velocity,candidateVelocity,velocityGuess)
    return PazyUVLMProblem(setup,nothing)
end

"""March a `PazyUVLMProblem`; returns it with `problem.results` filled."""
function solve!(problem::PazyUVLMProblem)
    (; acceptedWrench,actualAnimationTimeStep,aerodynamic,aerodynamic_loads,
        aerodynamic_nodal_load_history,airspeed_history,angleHistory,animation_frames,
        animation_stride,animation_time,candidateOffsets,candidate_grid,chord,
        chordwise_panels,couplingGeometryResidualHistory,couplingIterationsHistory,
        couplingLoadResidualHistory,coupling_geometry_tolerance,coupling_load_tolerance,
        coupling_maximum_iterations,coupling_relaxation,coupling_scheme,density,dt,
        finalAerodynamicLoads,geometryWorkspace,grid,gridGuess,hasStructuralStage,
        initial_equilibrium_state,integration,nSteps,nodal_loads,offsetsGuess,pazy,
        perturbation_amplitude,perturbation_duration,previousAerodynamicLoads,
        previous_grid,previous_offsets,progress_frequency,projectedSpan,
        root_axial_strain,root_curvature_2,root_curvature_3,
        save_aerodynamic_load_history,save_animation_history,save_structural_history,
        settling_time,sideslip,spanMap,sparFraction,stageFraction,stageState,structure,
        surface_history,sweepAngle,time,time_step_chords,tip_out_of_plane,
        tip_twist_degrees,vortex_offsets,wake_history,accepted_step_callback,
        coupling_display_iterations,weights,surface_velocity,nodeHistory,velocity,
        previous_velocity,candidateVelocity,velocityGuess) = problem.setup
    analytic = surface_velocity == :analytic
    # Vertex velocities passed to the UVLM: nothing keeps the grid difference.
    trial_velocities(v) = analytic ? [v] : nothing
    # Candidate vertex velocities of the current structural trial state.
    function candidate_velocity!()
        analytic || return nothing
        rates = pazy_node_rates(structure.model,nodeHistory,integration.γ,dt)
        wing_velocity!(candidateVelocity,rates,structure.model,chord,sparFraction,
            chordwise_panels,spanMap; sweepAngle)
        return rates
    end

    # 4. Partitioned coupling loop. Strong coupling iterates UVLM and
    # AeroBeams to a common interface state. Loose coupling evaluates UVLM once
    # on the extrapolated n+1 geometry and advances after one structural solve.
    # In both schemes, the wake advances exactly once per physical timestep.
    for i = 2:length(time)
        AeroBeams.update_time_state!(structure,i)
        AeroBeams.update_motion_basis_A!(structure,i)

        currentAirspeed = airspeed_history[i]

        # UVLM uses this speed in both its freestream and dimensional loads.
        aerodynamic.operatingPoint = UVLM.create_OperatingPoint(
            airspeed=currentAirspeed,density=density,
            angleOfAttack=angleHistory[i],sideslip=sideslip)
        aerodynamic.state.system.reference[] = UVLM.Reference(
            projectedSpan * chord,chord,projectedSpan,zeros(3),currentAirspeed,density)

        # The extrapolated geometry is the first n+1 interface guess. Reusing
        # the accepted grid would incorrectly impose zero wing velocity on the
        # first UVLM trial.
        gridGuess .= 2 .* grid .- previous_grid
        offsetsGuess .= 2 .* vortex_offsets .- previous_offsets
        analytic && (velocityGuess .= 2 .* velocity .- previous_velocity)

        # The external pulse is constant throughout all coupling iterations at
        # this physical time. It is not part of the aerodynamic load residual.
        phase = (time[i] - settling_time) / perturbation_duration
        tipForce = 0 < phase < 1 ?
                   perturbation_amplitude * sin(2pi * phase) * sinpi(phase)^2 : 0.0

        # The equivalent rates contain the accepted structural state at time n
        # and must be formed only once. Every inner solve is for the same n+1.
        AeroBeams.update_equivalent_states_rates!(structure)
        AeroBeams.begin_time_step!(structure,integration)
        hasStructuralStage && copyto!(stageState,structure.systemArrays.x)
        UVLM.begin_time_step!(aerodynamic)

        havePreviousLoads = false
        accepted_aerodynamic_loads = nothing
        geometry_residual = Inf
        load_residual = Inf
        coupling_iterations = 0
        coupling_converged = false

        function solve_trial_structure!(iteration)
            nodal_loads .= aerodynamic_loads
            nodal_loads[1,end] += tipForce
            if hasStructuralStage
                # Interpolate the two endpoint wrenches to the structural stage.
                AeroBeams.update_time_state!(structure,i)
                AeroBeams.update_motion_basis_A!(structure,i)
                structure.systemArrays.x .= stageState
                restore_pazy_stage_rates!(structure,integration)
                @. nodal_loads = (1 - stageFraction) * acceptedWrench + stageFraction * nodal_loads
            end
            apply_pazy_nodal_loads!(structure,nodal_loads,structure.time.state.timeNow)
            solve_pazy_time_step!(structure)
            structure.systemSolver.loadStepState.convergedFinalSolution ||
                error("AeroBeams failed at t=$(time[i]), coupling iteration $iteration")
            if hasStructuralStage
                stageState .= structure.systemArrays.x
                AeroBeams.complete_time_step!(structure,integration)
                nodal_loads .= aerodynamic_loads
                nodal_loads[1,end] += tipForce
                apply_pazy_nodal_loads!(structure,nodal_loads,time[i])
                AeroBeams.update_states!(structure)
            end
        end

        try
            if coupling_scheme == :loose
                coupling_iterations = 1

                # Explicit staggered pass: evaluate UVLM on the predicted n+1
                # geometry, then apply those loads in one AeroBeams solve. The
                # resulting interface mismatch is accepted without iteration.
                loads = UVLM.evaluate_trial!(aerodynamic; surfaces=[gridGuess],
                    surface_velocities=trial_velocities(velocityGuess))
                accepted_aerodynamic_loads = beam_loads!(
                    aerodynamic_loads,loads,offsetsGuess,spanMap)
                solve_trial_structure!(1)

                wing_geometry!(candidate_grid,candidateOffsets,structure.model,chord,
                    sparFraction,chordwise_panels,spanMap,geometryWorkspace; sweepAngle)
                candidate_velocity!()
                geometry_residual = maximum_absolute_difference(candidate_grid,gridGuess) / chord
                # A load convergence residual requires at least two FSI passes.
                load_residual = NaN
                coupling_converged = true

                coupling_display_iterations && println(
                    "  Loose FSI pass: r_geometry=$(geometry_residual), r_load=not applicable")
            else
                for couplingIteration = 1:coupling_maximum_iterations
                    coupling_iterations = couplingIteration

                    # The accepted UVLM state and operating point stay fixed during
                    # this step. Reuse an open trial only on its exact grid
                    # (never with analytic velocities, which the grid does not fix).
                    trial = aerodynamic.workspace
                    loads = if !analytic && trial.trialReady && trial.system.grids[1] == gridGuess
                        UVLM.dimensional_loads(trial.system)
                    else
                        UVLM.evaluate_trial!(aerodynamic; surfaces=[gridGuess],
                            surface_velocities=trial_velocities(velocityGuess))
                    end
                    beam_loads!(aerodynamic_loads,loads,offsetsGuess,spanMap)

                    # Apply aerodynamic loads and the prescribed pulse, then solve
                    # the full nonlinear AeroBeams step with its Newton iterations.
                    solve_trial_structure!(couplingIteration)

                    # Newton may replace structure.model during a retry. Always
                    # read the active model, not the original construction reference.
                    wing_geometry!(candidate_grid,candidateOffsets,structure.model,chord,
                        sparFraction,chordwise_panels,spanMap,geometryWorkspace; sweepAngle)
                    candidate_velocity!()
                    geometry_residual = maximum_absolute_difference(candidate_grid,gridGuess) / chord
                    load_residual =
                        !havePreviousLoads ? Inf :
                        interface_load_residual(
                            aerodynamic_loads,previousAerodynamicLoads,chord)

                    coupling_display_iterations && println(
                        "  FSI $couplingIteration: r_geometry=$(geometry_residual), " *
                        "r_load=$(load_residual)")

                    if geometry_residual <= coupling_geometry_tolerance &&
                       load_residual <= coupling_load_tolerance
                        # Make the uncommitted UVLM trial exactly match the accepted
                        # structural geometry. This still does not advance the wake.
                        sameTrial = candidate_grid == gridGuess &&
                                    (!analytic || candidateVelocity == velocityGuess)
                        finalLoads = sameTrial ? loads :
                            UVLM.evaluate_trial!(aerodynamic; surfaces=[candidate_grid],
                                surface_velocities=trial_velocities(candidateVelocity))
                        beam_loads!(finalAerodynamicLoads,finalLoads,candidateOffsets,spanMap)
                        finalLoadResidual = interface_load_residual(
                            finalAerodynamicLoads,aerodynamic_loads,chord)
                        if finalLoadResidual <= coupling_load_tolerance
                            accepted_aerodynamic_loads = finalAerodynamicLoads
                            load_residual = max(load_residual,finalLoadResidual)
                            coupling_converged = true
                            break
                        end
                        load_residual = max(load_residual,finalLoadResidual)
                    end

                    previousAerodynamicLoads .= aerodynamic_loads
                    havePreviousLoads = true
                    gridGuess .= (1 - coupling_relaxation) .* gridGuess .+
                                 coupling_relaxation .* candidate_grid
                    # Keep the moment arms consistent with the relaxed trial grid.
                    offsetsGuess .= (1 - coupling_relaxation) .* offsetsGuess .+
                                    coupling_relaxation .* candidateOffsets
                    analytic && (velocityGuess .= (1 - coupling_relaxation) .* velocityGuess .+
                                                  coupling_relaxation .* candidateVelocity)
                end

                coupling_converged || error(
                    "Strong coupling failed at t=$(time[i]) after " *
                    "$coupling_iterations iterations: r_geometry=$geometry_residual, " *
                    "r_load=$load_residual")
            end

            # Leave the load BCs consistent with the accepted aerodynamic trial.
            nodal_loads .= accepted_aerodynamic_loads
            if save_aerodynamic_load_history
                aerodynamic_nodal_load_history[:,:,i] .= accepted_aerodynamic_loads
            end
            nodal_loads[1,end] += tipForce
            apply_pazy_nodal_loads!(structure,nodal_loads,time[i])
            if hasStructuralStage
                acceptedWrench .= nodal_loads
                AeroBeams.update_states!(structure)
            end

            # Accept the structural geometry and advance the wake exactly once.
            previous_grid,grid,candidate_grid = grid,candidate_grid,previous_grid
            previous_offsets,vortex_offsets,candidateOffsets = vortex_offsets,candidateOffsets,previous_offsets
            if analytic
                # Copy, not swap: candidate_velocity! holds candidateVelocity.
                previous_velocity .= velocity
                velocity .= candidateVelocity
                accepted = pazy_node_rates(structure.model,nodeHistory,integration.γ,dt)
                nodeHistory.u .= accepted.u
                nodeHistory.p .= accepted.p
                nodeHistory.udot .= accepted.udot
                nodeHistory.pdot .= accepted.pdot
            end
            UVLM.commit_time_step!(aerodynamic)
        catch
            UVLM.rollback_time_step!(aerodynamic)
            rethrow()
        end

        couplingIterationsHistory[i] = coupling_iterations
        couplingGeometryResidualHistory[i] = geometry_residual
        couplingLoadResidualHistory[i] = load_residual

        save_structural_history && AeroBeams.save_time_step_data!(structure)
        tip_out_of_plane[i] = -structure.model.beams[1].elements[end].state.nodal.u2[1]
        tip_twist_degrees[i] = wingtip_twist_degrees(structure.model)
        rootSection = structure.model.assemblyData.elements[1].state.midpoint
        root_axial_strain[i] = rootSection.γ[1]
        root_curvature_2[i] = rootSection.κ[2]
        root_curvature_3[i] = rootSection.κ[3]
        if !isnothing(accepted_step_callback)
            accepted_step_callback(i,time[i],structure,aerodynamic)
        end
        if save_animation_history && ((i - 1) % animation_stride == 0 || i == length(time))
            save_wing_frame!(aerodynamic,surface_history,wake_history,animation_time)
        end
        if (i - 1) % progress_frequency == 0 || i == length(time)
            percent = round(100 * (i - 1) / nSteps; digits=1)
            loadResidualText = isfinite(load_residual) ?
                               string(round(load_residual; sigdigits=3)) : "n/a"
            println(
                "Step $(i-1)/$nSteps ($percent%), " *
                "t=$(round(time[i]; digits=4)) s, " *
                "U=$(round(currentAirspeed; digits=3)) m/s, " *
                "FSI=$coupling_iterations, " *
                "r_x=$(round(geometry_residual; sigdigits=3)), " *
                "r_F=$loadResidualText"
            )
        end
    end

    problem.results = (structural_problem=structure,aerodynamic_problem=aerodynamic,
        pazy_parameters=pazy.parameters,
        initial_equilibrium_state=initial_equilibrium_state,
        coupling_scheme=coupling_scheme,
        time=time,dt=dt,time_step_chords=time_step_chords,
        airspeed_history=airspeed_history,
        tip_out_of_plane=tip_out_of_plane,
        tip_bending_displacement=tip_out_of_plane,
        tip_twist_degrees=tip_twist_degrees,
        root_axial_strain=root_axial_strain,
        root_curvature_2=root_curvature_2,root_curvature_3=root_curvature_3,
        aerodynamic_nodal_load_history=aerodynamic_nodal_load_history,
        save_structural_history=save_structural_history,
        save_aerodynamic_load_history=save_aerodynamic_load_history,
        coupling_iterations=couplingIterationsHistory,
        coupling_geometry_residual=couplingGeometryResidualHistory,
        coupling_load_residual=couplingLoadResidualHistory,
        aerodynamic_surface_history=surface_history,wake_history=wake_history,
        animation_time=animation_time,animation_frames=animation_frames,
        animation_stride=animation_stride,
        animation_time_step=actualAnimationTimeStep)
    return problem
end

# Restore stage rate coefficients after recovering an endpoint trial geometry.
function restore_pazy_stage_rates!(problem,method)
    c = method.αm / (method.γ * method.αf * problem.time.state.Δt)
    b = method.αm / method.γ - 1
    assembly = problem.model.assemblyData
    AeroBeams.foreach_element(assembly.elementGroups) do element
        AeroBeams.set_element_equivalent_states_rates!(element,c,c,b,
            method.state.xBegin,method.state.xdotBegin,assembly.forceScaling)
    end
end

# Check full-load roundoff convergence before invoking native load stepping.
function solve_pazy_time_step!(problem)
    solver = problem.systemSolver
    roundoffTolerance = eps(Float64)
    if solver isa AeroBeams.NewtonRaphson &&
       solver.props.relTol * max(norm(problem.systemArrays.x),eps(Float64)) < roundoffTolerance
        x = problem.systemArrays.x
        xKnown = copy(x)
        lss,s = solver.loadStepState,solver.state
        lss.σ = 1.0
        s.skipJacobianUpdate = false
        s.skipAeroJacobianUpdate = false
        AeroBeams.fj!(problem)
        residualTolerance = min(solver.props.absTol,roundoffTolerance)
        if norm(problem.systemArrays.residual,Inf) < residualTolerance
            AeroBeams.solve_linear_system!(problem)
            if s.converged && norm(problem.systemArrays.Δx) < roundoffTolerance
                # Recheck the actual corrected state, never a partial-load
                # residual or the residual from before the Newton correction.
                AeroBeams.f!(problem)
                if norm(problem.systemArrays.residual,Inf) < residualTolerance
                    AeroBeams.update_states!(problem)
                    lss.loadstep = 1
                    lss.σStep = solver.loadStepProps.maxLoadFacStep
                    lss.xKnown = xKnown
                    lss.convergedLoadStep = true
                    lss.convergedFinalSolution = true
                    s.iter = 1
                    s.ϵ_abs = norm(problem.systemArrays.residual,Inf)
                    s.ϵ_rel = norm(problem.systemArrays.Δx) / max(norm(x),eps(Float64))
                    solver.props.displayStatus && println(
                        "Time step $(problem.time.state.timeIndex), load step 1, σ: 1.0, " *
                        "i: 1, ϵ_abs: $(s.ϵ_abs), ϵ_rel: $(s.ϵ_rel) (roundoff convergence)")
                    return nothing
                end
            end
        end
        # The probe did not establish convergence. Restore its input and let
        # AeroBeams apply the configured Newton iterations and load retries.
        copyto!(x,xKnown)
    end
    AeroBeams.solve_time_step!(problem)
    return nothing
end

# This example's BC order is: root clamp, then one six-component load per node.
# Updating numeric values on the ACTIVE model avoids copied closure/load arrays
# after a Newton retry. Refresh current v1 BC state for every trial wrench.
function apply_pazy_nodal_loads!(problem,nodal_loads,time)
    @assert size(nodal_loads,1) == 6
    @assert length(problem.model.BCs) == size(nodal_loads,2) + 1
    for node in axes(nodal_loads,2)
        bc = problem.model.BCs[node+1]
        AeroBeamsCoupling.set_nodal_wrench!(bc,view(nodal_loads,:,node),time)
    end
    return nothing
end

# Relative interface-load change. Forces and moments are normalized separately;
# moments use force*chord as their minimum physical scale.
# force_floor sets the minimum force scale in newtons.
function interface_load_residual(current,previous,chord; force_floor=1.0)
    size(current) == size(previous) || throw(DimensionMismatch("Interface load shapes differ"))
    forceScale,momentScale = force_floor,0.0
    forceChange,momentChange = 0.0,0.0
    for node in axes(current,2),d = 1:3
        forceScale = max(forceScale,abs(current[d,node]),abs(previous[d,node]))
        momentScale = max(momentScale,abs(current[d+3,node]),abs(previous[d+3,node]))
        forceChange = max(forceChange,abs(current[d,node] - previous[d,node]))
        momentChange = max(momentChange,abs(current[d+3,node] - previous[d+3,node]))
    end
    return max(forceChange / forceScale,momentChange / max(momentScale,forceScale * chord))
end

maximum_absolute_difference(a,b) = maximum(abs(a[i] - b[i]) for i in eachindex(a,b))

# Same wingtip-twist definition used by the AeroBeams Pazy examples: rotate
# the local chord direction and measure its angle out of the wing plane.
function wingtip_twist_degrees(model)
    elements = hasproperty(model,:beams) ? model.beams[1].elements : model.assemblyData.elements
    tipRotationLocal = elements[end].state.nodal.p2_b
    rotation = AeroBeams.rotation_tensor_WM(tipRotationLocal)
    chordDirection = rotation * [0.0; 1.0; 0.0]
    return asind(clamp(chordDirection[3],-1.0,1.0))
end

# Beam deformation -> aerodynamic grid. The chord rotates with each beam node.
# Also return the beam-node-to-vortex-vertex offsets in AeroBeams axes, so the
# reverse load transfer uses the same motion mapping (preserving virtual work).
function wing_geometry(model,chord,sparFraction,chordwise_panels,weights; sweepAngle=0.0)
    nNodes = size(weights,2) # Only the main wing belongs to the UVLM interface.
    workspace = (positions=zeros(3,nNodes),beam_grid=zeros(3,chordwise_panels + 1,nNodes))
    offsets = zeros(3,chordwise_panels + 1,nNodes)
    grid = zeros(3,chordwise_panels + 1,size(weights,1))
    wing_geometry!(grid,offsets,model,chord,sparFraction,chordwise_panels,create_SectionMap(weights),workspace; sweepAngle)
    return grid,workspace.positions,offsets
end

_pazy_wing_elements(model) = hasproperty(model,:beams) ? model.beams[1].elements : model.assemblyData.elements

# Nodal displacement u, WM rotation p and reference chord direction in basis A.
# Node 1 is the clamped root, whose prescribed values are enforced exactly:
# recovered beam outputs can have small residuals, which move the root off y=0
# and make its mirrored UVLM vortex nearly coincident.
function _pazy_node_state(elements,node,sweepAngle)
    if node == 1
        element = elements[1]
        u = UVLM.SVector(0.0,0.0,0.0)
        p = UVLM.SVector(0.0,0.0,0.0)
        reference_rotation = element.geometry.R0_n1
    else
        element = elements[node-1]
        u = element.state.nodal.u2
        p = element.state.nodal.p2
        reference_rotation = element.geometry.R0_n2
    end
    # The physical chord is rotated by +sweepAngle about local z relative
    # to the spar-normal local y (AeroBeams' R0*Rw⁺ convention). In the
    # undeformed wing it points forward, parallel to the freestream.
    referenceChord = UVLM.SMatrix{3,3}(reference_rotation) *
                     UVLM.SVector(-sin(sweepAngle),cos(sweepAngle),0.0)
    return u,p,referenceChord
end

function wing_geometry!(grid,vortex_offsets,model,chord,sparFraction,chordwise_panels,
    map::SectionMap,workspace; sweepAngle=0.0)
    elements = _pazy_wing_elements(model)
    nNodes = length(elements) + 1
    positions,beam_grid = workspace.positions,workspace.beam_grid
    size(grid) == (3,chordwise_panels + 1,length(map.nodes)) &&
        size(vortex_offsets) == size(beam_grid) == (3,chordwise_panels + 1,nNodes) &&
        size(positions) == (3,nNodes) && map.node_count == nNodes ||
        throw(DimensionMismatch("Pazy geometry workspace does not match mesh"))
    for node = 1:nNodes
        u,rotation,referenceChord = _pazy_node_state(elements,node,sweepAngle)
        if node == 1
            positions[:,node] = elements[1].assemblyData.r_n1
        else
            for d = 1:3
                positions[d,node] = elements[node-1].assemblyData.r_n2[d] + u[d]
            end
        end
        R = AeroBeams.rotation_tensor_WM(rotation)
        chordDirection =
            UVLM.SMatrix{3,3}(R) * referenceChord
        for k = 1:chordwise_panels+1
            chordFraction = (k - 1) / chordwise_panels
            offset = chordDirection *
                     ((sparFraction - chordFraction) * chord)
            beam_grid[1,k,node] = -(positions[2,node] + offset[2])
            beam_grid[2,k,node] = positions[3,node] + offset[3]
            beam_grid[3,k,node] = -(positions[1,node] + offset[1])
            # UVLM places each vortex row 1/4 panel aft of its grid row,
            # except the last row, which stays at the physical trailing edge.
            vortexFraction = k <= chordwise_panels ?
                             (k - 1 + 0.25) / chordwise_panels : 1.0
            distance = (sparFraction - vortexFraction) * chord
            for d = 1:3
                vortex_offsets[d,k,node] = chordDirection[d] * distance
            end
        end
    end
    section_points!(grid,map,(k,j,node) -> view(beam_grid,:,k,node))
    return grid,positions,vortex_offsets
end

"""Nodal displacements `u` and WM rotation parameters `p` of the wing beam (3 by node)."""
function pazy_node_parameters(model)
    elements = _pazy_wing_elements(model)
    nNodes = length(elements) + 1
    u,p = zeros(3,nNodes),zeros(3,nNodes)
    for node = 1:nNodes
        nodeU,nodeP,_ = _pazy_node_state(elements,node,0.0)
        u[:,node] .= nodeU
        p[:,node] .= nodeP
    end
    return (; u,p)
end

"""
    pazy_node_rates(model, history, γ, dt)

Nodal states and their end-of-step rates by the structural integrator's rule,
`ẋₙ₊₁ = (xₙ₊₁ - xₙ)/(γΔt) - (1-γ)/γ ẋₙ`, shared by AeroBeams' Newmark and
generalized-α methods. `history` holds the accepted `u`, `p`, `udot`, `pdot`.
"""
function pazy_node_rates(model,history,γ,dt)
    q = pazy_node_parameters(model)
    udot = (q.u .- history.u) ./ (γ * dt) .- (1 - γ) / γ .* history.udot
    pdot = (q.p .- history.p) ./ (γ * dt) .- (1 - γ) / γ .* history.pdot
    return (; q.u,q.p,udot,pdot)
end

"""
    wing_velocity!(velocity, rates, model, chord, sparFraction, chordwise_panels, map; sweepAngle)

Vertex velocities in UVLM axes, the time derivative of `wing_geometry!`:
`ẋ = Σ w A(u̇ + ω × o)`, with the nodal rates of `pazy_node_rates` and the
spatial angular velocity `ω = vee(Ṙ Rᵀ)` of each node in basis A.
"""
function wing_velocity!(velocity,rates,model,chord,sparFraction,chordwise_panels,
    map::SectionMap; sweepAngle=0.0)
    elements = _pazy_wing_elements(model)
    nNodes = length(elements) + 1
    map.node_count == nNodes && size(rates.udot) == size(rates.pdot) == (3,nNodes) ||
        throw(DimensionMismatch("Pazy nodal rates do not match the mesh"))
    nodeVelocities = Vector{UVLM.SVector{3,Float64}}(undef,nNodes)
    omegas = similar(nodeVelocities)
    chordDirections = similar(nodeVelocities)
    for node = 1:nNodes
        _,_,referenceChord = _pazy_node_state(elements,node,sweepAngle)
        p = rates.p[:,node]
        chordDirections[node] = UVLM.SMatrix{3,3}(AeroBeams.rotation_tensor_WM(p)) * referenceChord
        omegas[node] = wm_spatial_angular_kinematics(p,rates.pdot[:,node],zeros(3)).omega
        nodeVelocities[node] = rates.udot[:,node]
    end
    A = UVLM.SMatrix{3,3}(A_TO_UVLM)
    return section_points!(velocity,map,
        (k,j,node) -> A * (nodeVelocities[node] + cross(omegas[node],
            chordDirections[node] * ((sparFraction - (k - 1) / chordwise_panels) * chord))))
end

# Reverse of wing_geometry: x_a = sum(weight * (node_position + node_offset)).
# F_node = sum(weight * F_a); M_node = sum(weight * node_offset x F_a).
# Using the interpolated aero point minus the beam position instead would add
# spurious spanwise lever arms and would not preserve virtual work.
function beam_loads(loads,vortex_offsets,weights)
    nodal_loads = zeros(6,size(weights,2))
    return beam_loads!(nodal_loads,loads,vortex_offsets,create_SectionMap(weights))
end

function beam_loads!(nodal_loads,loads,vortex_offsets,map::SectionMap)
    forces = loads.forces[1]
    @assert size(vortex_offsets) == (3,size(forces,1),map.node_count)
    @assert size(forces,2) == length(map.nodes)
    # UVLM forces in AeroBeams basis A, applied at the vortex offsets.
    force(k,j) = (f = forces[k,j]; UVLM.SVector(-f[3],-f[1],f[2]))
    arm(k,j,node) = UVLM.SVector(vortex_offsets[1,k,node],vortex_offsets[2,k,node],vortex_offsets[3,k,node])
    return section_loads!(nodal_loads,map,force,arm,size(forces,1))
end

# Copy the current geometry, because the solver changes it at the next step.
function save_wing_frame!(aerodynamic,surfaces,wakes,times)
    system = aerodynamic.state.system
    push!(surfaces,deepcopy(system.surfaces))
    push!(wakes,[deepcopy(system.wakes[1][1:system.nwake[1],:])])
    push!(times,aerodynamic.state.timeNow)
end
