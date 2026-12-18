# Pazy wing with windmilling propellers: the reference data that the shared
# nonlinear wing–propeller interface reads, under the names of the Chang reference
# (span nodes, chord, UVLM grids, rotor, mount and time grid). FORMULATION.md §13.

"""Resolved Pazy settings, derived parameters and aerodynamic options."""
struct PazyReferenceModel{C,P,A}
    config::C
    parameters::P
    aerodynamic_options::A
end

_or_scaled(value,scaled) = isnothing(value) ? scaled : value

"""
    resolve_pazy_config(config)

Fill every `nothing` of the propeller, nacelle, flow, core and wake settings of
cases/pazy_case.jl: the value of the rotor design, of Xu's case scaled by
`config.scaling` (nacelle, mount, :xu_scaled rotor), or the automatic value of the
case file. Returns the complete configuration.
"""
function resolve_pazy_config(config)
    config = deepcopy(config)
    config.model == :pazy || throw(ArgumentError("Not a Pazy configuration (model = $(config.model))"))
    s = config.scaling
    scaled = scale_xu_propeller(; length_scale=s.length_scale,velocity_scale=s.velocity_scale,
        density_scale=s.density_scale,rigid_body_correction=s.rigid_body_correction)
    pr,n,sim = config.propeller,config.nacelle,config.simulation
    _,_,chord,referenceAxis,_ = AB.geometrical_properties_Pazy(; mesh=config.wing.mesh,Λ=0.0,
        useAePW3Matrices=config.wing.use_aepw3_matrices)

    # Propeller: the selected design (src/PazyRotor.jl). :xu_scaled takes Xu's rotor,
    # scaled; its default rpm gives Xu's advance ratio at the scaled airspeed.
    pr.design in (:bohnisch_blade,:practical_blade,:xu_scaled) ||
        throw(ArgumentError("propeller.design must be :bohnisch_blade, :practical_blade or :xu_scaled"))
    practical = pr.design == :practical_blade
    # Operation: nothing is constant pitch for the practical rotor, constant rpm otherwise.
    operation = something(pr.operation,practical ? :constant_pitch : :constant_rpm)
    operation in (:constant_rpm,:constant_pitch) ||
        throw(ArgumentError("propeller.operation must be :constant_rpm or :constant_pitch"))
    practical || isnothing(pr.pitch_over_diameter) ||
        throw(ArgumentError("propeller.pitch_over_diameter applies to :practical_blade only"))
    xu,sp = pr.design == :xu_scaled,scaled.propeller
    b = practical ? PAZY_PRACTICAL_BLADE : PAZY_BOHNISCH_BLADE
    radius = Float64(_or_scaled(pr.radius_m,xu ? sp.radius_m : b.radius_m))
    referenceSpeed = Float64(_or_scaled(pr.reference_speed_mps,xu ? scaled.flow.freestream_speed_mps : 40.0))
    speed = Float64(_or_scaled(sim.freestream_speed_mps,referenceSpeed))
    eta = isnothing(pr.attachment_eta) ? [sp.attachment_eta] : collect(pr.attachment_eta)
    propeller = merge(pr,(;
        operation,
        radius_m=radius,
        root_radius_m=Float64(_or_scaled(pr.root_radius_m,xu ? sp.root_radius_m : b.root_fraction * radius)),
        chord_m=Float64(_or_scaled(pr.chord_m,xu ? sp.chord_m : b.chord_over_radius * radius)),
        blades=Int(_or_scaled(pr.blades,xu ? sp.blades : b.blades)),
        pitch_over_diameter=practical ? Float64(_or_scaled(pr.pitch_over_diameter,b.pitch_over_diameter)) : nothing,
        attachment_eta=Float64.(eta),
        rpm=Float64(_or_scaled(pr.rpm,xu ? 30referenceSpeed / (sp.advance_ratio * radius) : 8000.0)),
        reference_speed_mps=referenceSpeed))
    coreRadius = Float64(_or_scaled(config.aerodynamic.core_radius_m,0.014 * propeller.chord_m))
    simulation = merge(sim,(; freestream_speed_mps=speed))
    aerodynamic = merge(config.aerodynamic,(; core_radius_m=coreRadius))
    w = config.wake
    propellerRows = isnothing(w.maximum_rows_propeller) ?
                    ceil(Int,360 * w.retained_revolutions_propeller / simulation.azimuth_step_deg) :
                    w.maximum_rows_propeller
    numerics = pazy_rotor_numerics(coreRadius,simulation.azimuth_step_deg,propellerRows)
    # Fixed pitch, beta75 left as nothing: the practical blade as built (no collective);
    # otherwise the zero-torque blade angle at rpm and the reference airspeed.
    if propeller.operation == :constant_pitch && isnothing(propeller.beta75_deg)
        referenceJ = referenceSpeed / (propeller.rpm / 60 * 2radius)
        β75 = practical ? practical_design_beta75_deg(propeller) :
              windmilling_beta75_deg(propeller,numerics,referenceJ)
        propeller = merge(propeller,(; beta75_deg=β75))
    end

    # Nacelle and mount. :xu_scaled: a given mass scales the scaled-Xu first moment
    # and inertias left as nothing (same centre of mass and radii of gyration).
    # :bohnisch_masses: rotor and motor point masses; :components: point components
    # with their own inertias (src/PazyRotor.jl).
    # K = I*(2*pi*f)^2 unless given, so the mount frequency is kept.
    sn = scaled.nacelle
    model = something(n.model,practical ? :components : xu ? :xu_scaled : :bohnisch_masses)
    model in (:bohnisch_masses,:components,:xu_scaled) ||
        throw(ArgumentError("nacelle.model must be :bohnisch_masses, :components or :xu_scaled"))
    pivot = Float64(_or_scaled(n.pivot_from_ea_m,sn.pivot_from_ea_m))
    hub = Float64(_or_scaled(n.hub_from_pivot_m,-(referenceAxis * chord + 0.045) - pivot))
    if model == :xu_scaled
        massRatio = isnothing(n.mass_kg) ? 1.0 : n.mass_kg / sn.mass_kg
        body = (; mass_kg=Float64(_or_scaled(n.mass_kg,sn.mass_kg)),
            first_moment_kgm=massRatio * sn.first_moment_kgm,
            pitch_yaw_inertia_kgm2=massRatio * sn.pitch_yaw_inertia_kgm2,
            spin_inertia_kgm2=massRatio * sn.spin_inertia_kgm2,
            hub_from_pivot_m=sn.hub_from_pivot_m)
    elseif model == :components
        masses = component_nacelle(propeller.radius_m; drive=n.drive,rotor_mass_kg=n.rotor_mass_kg,
            motor_mass_kg=n.motor_mass_kg,motor_cg_from_pivot_m=n.motor_cg_from_pivot_m,hub_from_pivot_m=hub,
            pivot_from_ea_m=pivot,leading_edge_from_ea_m=-referenceAxis * chord)
        body = merge(masses,(; mass_kg=Float64(_or_scaled(n.mass_kg,masses.mass_kg))))
    else
        masses = bohnisch_nacelle(propeller.radius_m; rotor_mass_kg=n.rotor_mass_kg,
            motor_mass_kg=n.motor_mass_kg,hub_from_pivot_m=hub,motor_cg_from_pivot_m=n.motor_cg_from_pivot_m)
        body = merge(masses,(; mass_kg=Float64(_or_scaled(n.mass_kg,masses.mass_kg))))
    end
    inertia = Float64(_or_scaled(n.pitch_yaw_inertia_kgm2,body.pitch_yaw_inertia_kgm2))
    spinInertia = Float64(_or_scaled(n.spin_inertia_kgm2,body.spin_inertia_kgm2))
    hubFromPivot = Float64(_or_scaled(n.hub_from_pivot_m,body.hub_from_pivot_m))
    dampingRatio = Float64(_or_scaled(n.damping_ratio,sn.damping_ratio))
    # Mount stiffness: given numbers; else K = I_P (2 pi f)^2 at a given frequency; else
    # the default stiffness of the rotor design (PAZY_MOUNT_STIFFNESS_NM_PER_RAD), or Xu's
    # scaled frequency for the :xu_scaled nacelle. stiffness_ratio then scales both.
    baseStiffness = if !isnothing(n.mounting_frequency_hz)
        inertia * (2pi * Float64(n.mounting_frequency_hz))^2
    elseif model != :xu_scaled && haskey(PAZY_MOUNT_STIFFNESS_NM_PER_RAD,propeller.design)
        PAZY_MOUNT_STIFFNESS_NM_PER_RAD[propeller.design]
    else
        inertia * (2pi * Float64(sn.mounting_frequency_hz))^2
    end
    ratio = Float64(n.stiffness_ratio)
    isfinite(ratio) && ratio > 0 || throw(ArgumentError("nacelle.stiffness_ratio must be finite and positive"))
    n.locked isa Bool || throw(ArgumentError("nacelle.locked must be true or false"))
    pitchStiffness = ratio * Float64(something(n.pitch_stiffness_nm_per_rad,baseStiffness))
    yawStiffness = ratio * Float64(something(n.yaw_stiffness_nm_per_rad,baseStiffness))
    pitchStiffness > 0 && yawStiffness > 0 ||
        throw(ArgumentError("nacelle pitch and yaw stiffness must be positive"))
    nacelle = merge(n,(;
        model,
        rotor_mass_kg=get(body,:rotor_mass_kg,nothing),
        motor_mass_kg=get(body,:motor_mass_kg,nothing),
        motor_cg_from_pivot_m=get(body,:motor_cg_from_pivot_m,nothing),
        mass_kg=body.mass_kg,
        first_moment_kgm=Float64(_or_scaled(n.first_moment_kgm,body.first_moment_kgm)),
        pitch_yaw_inertia_kgm2=inertia,
        spin_inertia_kgm2=spinInertia,
        stiffness_ratio=ratio,
        # The pitch frequency of the final mount (after stiffness_ratio).
        mounting_frequency_hz=sqrt(pitchStiffness / inertia) / 2pi,
        pitch_stiffness_nm_per_rad=pitchStiffness,
        yaw_stiffness_nm_per_rad=yawStiffness,
        damping_ratio=dampingRatio,
        pivot_from_ea_m=pivot,
        hub_from_pivot_m=hubFromPivot,
        components=get(body,:components,nothing)))

    # Pitch pulse scaled with the mount: a sixth of the mount period (from the pitch
    # stiffness), peak moment K*theta_static. The same peak rotation at every mount.
    x = config.excitation
    pitchFrequency = sqrt(nacelle.pitch_stiffness_nm_per_rad / inertia) / 2pi
    excitation = merge(x,(;
        impulse_duration_s=Float64(_or_scaled(x.impulse_duration_s,1 / (6pitchFrequency))),
        impulse_magnitude_nm=Float64(_or_scaled(x.impulse_magnitude_nm,
            nacelle.pitch_stiffness_nm_per_rad * deg2rad(x.impulse_static_rotation_deg)))))

    # Wake rows, as resolve_chang_reference: wing rows from the wake length in chords
    rotorSpeed = pazy_operating_point(propeller,numerics,speed).Ω
    timeStep = something(config.solver.time_step_s,deg2rad(simulation.azimuth_step_deg) / rotorSpeed)
    wingRows = isnothing(w.maximum_rows_wing) ?
               max(1,ceil(Int,w.wing_chords * chord / (speed * timeStep))) : w.maximum_rows_wing
    wake = merge(w,(; maximum_rows_wing=wingRows,maximum_rows_propeller=propellerRows))
    resolved = merge(config,(; propeller,nacelle,simulation,aerodynamic,wake,excitation))
    validate_pazy_config(resolved)
    return resolved
end

function validate_pazy_config(config)
    w,pr,n,sim = config.wing,config.propeller,config.nacelle,config.simulation
    w.mesh in (:nominal,:refined) || throw(ArgumentError("wing.mesh must be :nominal or :refined"))
    operating = pazy_operating_point(pr,pazy_rotor_numerics(config),sim.freestream_speed_mps)
    for (label,value) in (
        ("Propeller radius",pr.radius_m),("Blade chord",pr.chord_m),("Rotor speed",pr.rpm),
        ("Advance ratio",operating.advance_ratio),
        ("Reference speed",pr.reference_speed_mps),("Airspeed",sim.freestream_speed_mps),
        ("Air density",sim.air_density_kgpm3),("Azimuth step",sim.azimuth_step_deg),
        ("End time",sim.end_time_s),("Core radius",config.aerodynamic.core_radius_m),
        ("Nacelle mass",n.mass_kg),("Nacelle pitch/yaw inertia",n.pitch_yaw_inertia_kgm2),
        ("Spin inertia",n.spin_inertia_kgm2),("Pitch stiffness",n.pitch_stiffness_nm_per_rad),
        ("Yaw stiffness",n.yaw_stiffness_nm_per_rad),("Wing wake rows",config.wake.maximum_rows_wing),
        ("Propeller wake rows",config.wake.maximum_rows_propeller))
        isfinite(value) && value > 0 || throw(ArgumentError("$label must be finite and positive"))
    end
    for (label,value) in (
        ("Wing spanwise panels",w.spanwise_panels),("Wing chordwise panels",w.chordwise_panels),
        ("Number of blades",pr.blades),("Blade radial panels",pr.radial_panels),
        ("Blade chordwise panels",pr.chordwise_panels))
        value >= 1 || throw(ArgumentError("$label must be positive"))
    end
    0 <= pr.root_radius_m < pr.radius_m ||
        throw(ArgumentError("The blade root radius must be nonnegative and below the tip radius"))
    -90 < operating.beta75_deg < 90 || throw(ArgumentError("beta75_deg must lie in (-90, 90)"))
    pr.design != :practical_blade || (isfinite(pr.pitch_over_diameter) && pr.pitch_over_diameter > 0) ||
        throw(ArgumentError("propeller.pitch_over_diameter must be finite and positive"))
    x = config.excitation
    isfinite(x.impulse_duration_s) && x.impulse_duration_s > 0 && isfinite(x.impulse_magnitude_nm) ||
        throw(ArgumentError("The pulse needs a positive duration and a finite magnitude"))
    all(isfinite,(n.first_moment_kgm,n.pivot_from_ea_m,n.hub_from_pivot_m)) ||
        throw(ArgumentError("Nacelle first moment and offsets must be finite"))
    isfinite(n.damping_ratio) && n.damping_ratio >= 0 ||
        throw(ArgumentError("Mount damping ratio must be finite and nonnegative"))
    n.pitch_yaw_inertia_kgm2 * n.mass_kg >= n.first_moment_kgm^2 * (1 - 1e-12) ||
        throw(ArgumentError("Nacelle inertia is smaller than its first moment allows"))
    isempty(pr.attachment_eta) && throw(ArgumentError("At least one propeller attachment is required"))
    all(0 .< pr.attachment_eta .<= 1) ||
        throw(ArgumentError("Propeller attachment eta values must lie in (0, 1]"))
    sim.near_field_force_model == :imperial ||
        throw(ArgumentError("The nonlinear interface uses the corrected :imperial near-field forces"))
    !w.symmetric || iszero(sim.sideslip_deg) ||
        throw(ArgumentError("Nonzero sideslip requires wing.symmetric = false"))
    return nothing
end

"""
    build_pazy_reference(config)

Resolve the Pazy case settings (`resolve_pazy_config`) and derive the reference
parameters: the Pazy structural stations (`AeroBeams.geometrical_properties_Pazy`,
beam reference axis on x = 0), the rectangular UVLM wing, the blades and rotor
speed of the operating point (src/PazyRotor.jl), the mount and the time grid.
"""
function build_pazy_reference(config)
    c = resolve_pazy_config(config)
    w,pr,n,sim = c.wing,c.propeller,c.nacelle,c.simulation
    nElements,span,chord,referenceAxis,normalizedNodes = AB.geometrical_properties_Pazy(;
        mesh=w.mesh,Λ=0.0,useAePW3Matrices=w.use_aepw3_matrices)
    spanNodes = span .* normalizedNodes
    nodeCount = nElements + 1
    # The beam reference axis lies on x = 0; the leading edge is upstream of it.
    xLE = -referenceAxis * chord
    attachmentNodes = [argmin(abs.(spanNodes .- eta * span)) for eta in pr.attachment_eta]
    allunique(attachmentNodes) || throw(ArgumentError("Two propellers share one structural node"))
    all(>(1),attachmentNodes) || throw(ArgumentError("A propeller cannot sit on the clamped root node"))
    if w.symmetric
        minimum(spanNodes[attachmentNodes]) > pr.radius_m || throw(ArgumentError(
            "With the wing image, the propeller disk must not cross the root plane"))
    end
    R,V = pr.radius_m,sim.freestream_speed_mps
    # Rotor speed, advance ratio and blade angle of the operation at this airspeed
    operating = pazy_operating_point(pr,pazy_rotor_numerics(c),V)
    Ω,J,β75 = operating.Ω,operating.advance_ratio,operating.beta75_deg
    radialFraction = range(pr.root_radius_m / R,1.0; length=pr.radial_panels + 1)
    twists = pazy_blade_grid_angles(pr,radialFraction,β75)
    timeStep = deg2rad(sim.azimuth_step_deg) / Ω
    t = range(0.0,sim.end_time_s,step=timeStep)
    length(t) >= 2 || throw(ArgumentError("Simulation duration must cover at least one time step"))
    alpha,beta = deg2rad(sim.angle_of_attack_deg),deg2rad(sim.sideslip_deg)
    e,h = n.pivot_from_ea_m,n.hub_from_pivot_m
    parameters = (;
        # Wing: structural stations on the beam reference axis
        span_length=span,span_nodes=spanNodes,Ne=nElements,nnodes=nodeCount,
        chord=fill(chord,nodeCount),xle_distribution=fill(xLE,nodeCount),
        reference_axis_fraction=referenceAxis,
        # UVLM wing grid (rectangular)
        xle=[xLE,xLE],yle=[0.0,span],zle=[0.0,0.0],chord_geo=[chord,chord],
        theta_geo=[0.0,0.0],phi_geo=[0.0,0.0],
        spacing_s_wing=UVLM.Uniform(),spacing_c_wing=UVLM.Uniform(),
        mirror_wing=false,symmetric_wing=w.symmetric,
        ns_wing=w.spanwise_panels,nc_wing=w.chordwise_panels,
        # Propellers
        Npropellers=length(attachmentNodes),prop_attach_nodes=attachmentNodes,
        propeller_span_positions=spanNodes[attachmentNodes],
        R_prop=R,root_radius_prop=pr.root_radius_m,c_prop=pr.chord_m,Nb_prop=pr.blades,
        ns_prop=pr.radial_panels,nc_prop=pr.chordwise_panels,blade_twists_prop=collect(twists),
        advance_ratio=J,beta75_deg=β75,Ω,rotation_rpm=Ω * 60 / (2pi),
        Ix_prop=n.spin_inertia_kgm2,
        # Mount: hinge springs (rigid pylon); the beam pylon runs from the node to the hub
        Kθ_prop=n.pitch_stiffness_nm_per_rad,Kψ_prop=n.yaw_stiffness_nm_per_rad,
        L_pylon=-(e + h),
        # Flow and time grid
        Vinf=V,alpha,beta,fs=(; alpha,beta),Sref=span * chord,cref=chord,
        ref=UVLM.Reference(span * chord,chord,span,zeros(3),V,sim.air_density_kgpm3),
        t,dt=fill(timeStep,length(t) - 1))
    radius = c.aerodynamic.core_radius_m
    options = (; core_radius_m=radius,elastic_axis_fraction=referenceAxis,
        finite_core=(chordLength,segmentLength) -> radius,
        propeller_pivot_offset_A=SVector(0.0,0.0,0.0),
        # Rigid nacelle about the pivot (rigid_pylon_reference sets the same values).
        physical_hub_center_A=SVector(e + h,0.0,0.0),
        load_center_A=SVector(h,0.0,0.0),
        maximum_wake_rows_wing=c.wake.maximum_rows_wing,
        maximum_wake_rows_propeller=c.wake.maximum_rows_propeller)
    return PazyReferenceModel(c,parameters,options)
end

# Aerodynamic interface (AerodynamicInterface.jl): the blades start at the root radius.
_propeller_root_radius(reference::PazyReferenceModel) = reference.parameters.root_radius_prop
_reference_label(::PazyReferenceModel) = "Pazy"
