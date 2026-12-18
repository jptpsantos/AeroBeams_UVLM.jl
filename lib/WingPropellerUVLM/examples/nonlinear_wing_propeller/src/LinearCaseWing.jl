# Xu and Bohnisch wing–propeller cases of wing_propeller_aeroelastic on the
# nonlinear AeroBeams wing (FORMULATION.md §14). The physical data, the meshes,
# the blade grids and the rotor speed law are those of the linear model's case
# files, so the two models can be compared on one case definition.

include(joinpath(UVLM_ROOT,"examples","wing_propeller_aeroelastic","src","WingPropellerAeroelastic.jl"))
const WPA = WingPropellerAeroelastic

# Groups of a :xu or :bohnisch configuration whose keys are settings of the linear case file.
const LINEAR_CASE_SECTIONS = (:wing,:propeller,:structural,:simulation,:aerodynamic,:wake)

"""Resolved settings, derived parameters and aerodynamic options of a Xu or Bohnisch case.

`settings` are the linear case-file settings with this configuration's values,
and `case` the linear model's case description built from them
(`WingPropellerAeroelastic.create_case`): the linear counterpart of this case.
"""
struct LinearCaseReferenceModel{C,P,A,S,K}
    config::C
    parameters::P
    aerodynamic_options::A
    settings::S
    case::K
end

"""
    linear_case_settings(config)

Settings of `wing_propeller_aeroelastic/cases/<model>_case.jl` with each value
of `config` that is not `nothing`, in the groups and under the keys of that file,
and the fixed finite-core radius of the nonlinear case.
"""
function linear_case_settings(config)
    config.model in (:xu,:bohnisch) || throw(ArgumentError("Not a Xu or Bohnisch configuration"))
    settings = WPA.reference_parameters(config.model)
    for section in LINEAR_CASE_SECTIONS
        hasproperty(config,section) || continue
        values = getproperty(settings,section)
        for (key,value) in pairs(getproperty(config,section))
            (isnothing(value) || !haskey(values,key)) && continue
            # Bohnisch: trim_condition = :fixed runs at the fixed beta75_deg.
            value = key == :trim_condition && value == :fixed ? nothing : value
            values = merge(values,NamedTuple{(key,)}((value,)))
        end
        settings = merge(settings,NamedTuple{(section,)}((values,)))
    end
    # One fixed core for every surface: nothing takes chord_core_factor * blade chord.
    core = something(config.aerodynamic.core_radius_m,
        settings.aerodynamic.chord_core_factor * settings.propeller.blade_chord_m)
    isfinite(core) && core > 0 || throw(ArgumentError("The core radius must be positive"))
    return merge(settings,(aerodynamic=merge(settings.aerodynamic,(; core_radius_m=Float64(core))),))
end

"""
    build_linear_case_reference(config)

Reference data of a `:xu` or `:bohnisch` configuration under the names of the
Chang reference: the structural stations and wing of the linear case, its blade
grids, rotor speed, rigid mount and the time grid of one azimuth step.
"""
function build_linear_case_reference(config)
    config = deepcopy(config)
    settings = linear_case_settings(config)
    # The spanwise panels are a keyword of create_case, as in run_case.jl.
    case = WPA.create_case(config.model,settings; wing_spanwise_panels=settings.wing.spanwise_panels)
    case = WPA.case_at_airspeed(case,case.operating_condition.freestream_speed)
    wing,geometry,aerodynamic,operating = case.wing,case.wing.geometry,case.aerodynamic,case.operating_condition
    rotors = case.propellers
    isempty(rotors) && throw(ArgumentError("At least one propeller is required"))
    rotor = first(rotors)
    for r in rotors
        (r.radius,r.blade_chord,r.blades,r.radial_panels,r.chordwise_panels,r.blade_twists) ==
        (rotor.radius,rotor.blade_chord,rotor.blades,rotor.radial_panels,rotor.chordwise_panels,
            rotor.blade_twists) || throw(ArgumentError("All propellers must have the same blades"))
    end
    spanNodes = collect(Float64,wing.span_nodes)
    iszero(first(spanNodes)) || throw(ArgumentError("The wing root must lie at y = 0"))
    span = last(spanNodes)
    fraction = spanNodes ./ span
    chord = geometry.root_chord .+ (geometry.tip_chord - geometry.root_chord) .* fraction
    xle = geometry.xle_root .+ (geometry.xle_tip - geometry.xle_root) .* fraction
    eaX = xle .+ geometry.elastic_axis_fraction .* chord
    maximum(abs.(eaX .- first(eaX))) <= 1e-10 || throw(ArgumentError(
        "The nonlinear wing needs a straight elastic axis (constant x)"))
    Ω = UVLM.propeller_angular_speed(rotor,operating)
    all(r -> UVLM.propeller_angular_speed(r,operating) == Ω,rotors) ||
        throw(ArgumentError("All propellers must turn at one speed"))
    sim = settings.simulation
    timeStep = deg2rad(sim.azimuth_step_deg) / abs(Ω)
    t = range(0.0,sim.end_time_s,step=timeStep)
    length(t) >= 2 || throw(ArgumentError("Simulation duration must cover at least one time step"))
    V,ρ = operating.freestream_speed,operating.air_density
    meanChord = (geometry.root_chord + geometry.tip_chord) / 2
    area = span * meanChord
    pivot = get(aerodynamic,:pivot_offset,SVector(0.0,0.0,0.0))
    hub = get(aerodynamic,:hub_offset,SVector(0.0,0.0,0.0))
    iszero(pivot[2]) && iszero(pivot[3]) && iszero(hub[2]) && iszero(hub[3]) ||
        throw(ArgumentError("The pivot and hub offsets must lie along the chord"))
    e,h = pivot[1],hub[1]
    nodes = [Int(r.attachment_node) for r in rotors]
    all(>(1),nodes) || throw(ArgumentError("A propeller cannot sit on the clamped root node"))
    wingChords = WPA.setting_for_propellers(settings.wake.wing_chords,length(rotors))
    parameters = (;
        # Wing: structural stations on the elastic axis
        span_length=span,span_nodes=spanNodes,Ne=length(spanNodes) - 1,nnodes=length(spanNodes),
        chord,xle_distribution=xle,reference_axis_fraction=geometry.elastic_axis_fraction,
        # UVLM wing grid
        xle=[geometry.xle_root,geometry.xle_tip],yle=[0.0,span],zle=[0.0,0.0],
        chord_geo=[geometry.root_chord,geometry.tip_chord],theta_geo=[0.0,0.0],phi_geo=[0.0,0.0],
        spacing_s_wing=UVLM.Uniform(),spacing_c_wing=UVLM.Uniform(),
        mirror_wing=get(aerodynamic,:mirror,false),symmetric_wing=aerodynamic.symmetric,
        ns_wing=aerodynamic.spanwise_panels,nc_wing=aerodynamic.chordwise_panels,
        # Propellers
        Npropellers=length(rotors),prop_attach_nodes=nodes,propeller_span_positions=spanNodes[nodes],
        R_prop=rotor.radius,root_radius_prop=Float64(get(rotor,:root_radius,0.0)),
        c_prop=rotor.blade_chord,Nb_prop=rotor.blades,ns_prop=rotor.radial_panels,
        nc_prop=rotor.chordwise_panels,blade_twists_prop=collect(Float64,rotor.blade_twists),
        beta75_deg=rotor.beta75_deg,Ω,rotation_rpm=Ω * 60 / (2pi),Ix_prop=rotor.spin_inertia,
        # Mount (rigid pylon about the pivot)
        Kθ_prop=rotor.pitch_stiffness,Kψ_prop=rotor.yaw_stiffness,L_pylon=-(e + h),
        # Flow and time grid
        Vinf=V,alpha=operating.angle_of_attack,beta=operating.sideslip,
        fs=(; alpha=operating.angle_of_attack,beta=operating.sideslip),Sref=area,cref=meanChord,
        ref=UVLM.Reference(area,meanChord,span,SVector(first(eaX),0.0,0.0),V,ρ),
        t,dt=fill(timeStep,length(t) - 1))
    radius = settings.aerodynamic.core_radius_m
    options = (; core_radius_m=radius,elastic_axis_fraction=geometry.elastic_axis_fraction,
        finite_core=(chordLength,segmentLength) -> radius,
        propeller_pivot_offset_A=SVector(0.0,0.0,0.0),
        physical_hub_center_A=SVector(e + h,0.0,0.0),
        load_center_A=SVector(h,0.0,0.0),
        maximum_wake_rows_wing=max(1,ceil(Int,wingChords * meanChord / (V * timeStep))),
        maximum_wake_rows_propeller=max(1,ceil(Int,settings.wake.propeller_revolutions * 360 /
                                                  sim.azimuth_step_deg)))
    # The configuration carries the resolved flow and core, as resolve_pazy_config.
    simulation = merge(config.simulation,(; freestream_speed_mps=V,air_density_kgpm3=ρ,
        end_time_s=Float64(sim.end_time_s),azimuth_step_deg=Float64(sim.azimuth_step_deg),
        interaction_on=sim.interaction_on))
    config = merge(config,(; simulation,aerodynamic=merge(config.aerodynamic,(; core_radius_m=radius))))
    return LinearCaseReferenceModel(config,parameters,options,settings,case)
end

# Element mean of a property given as one value or one value per node.
_element_value(value::Real,element) = Float64(value)
_element_value(value::AbstractVector,element) = (value[element] + value[element+1]) / 2

"""
    linear_case_wing_sections(reference; shear_stiffness, bending_rotary_inertia_fraction)

AeroBeams section matrices, per element, of the linear case's wing in the
section axes (span, chord aft, down). Stiffness: diag(EA, GA, GA, GJ, EI_out,
EI_in) with the case's EA, GJ and bending stiffnesses (EA and EI_in raised by
its inactive multiplier) and a large shear stiffness (Euler–Bernoulli limit).
Inertia: mass m with the centre of mass `cg_offset_chord` aft of the elastic
axis, torsional inertia I_α about it, the same inertia for in-plane rotation
and a small rotary inertia of the bending slope.
"""
function linear_case_wing_sections(reference::LinearCaseReferenceModel;
    shear_stiffness=1e12,bending_rotary_inertia_fraction=1e-4)
    w = reference.case.wing
    k,inertia = w.stiffness,w.inertia
    all(iszero,vcat(get(k,:EI_coupling,0.0))) ||
        throw(ArgumentError("Bending coupling stiffness is not supported by this adapter"))
    w.mass_model == :consistent_distributed || throw(ArgumentError(
        "The adapter reads distributed wing inertia (mass_model = :consistent_distributed)"))
    stiffness,inertias = Matrix{Float64}[],Matrix{Float64}[]
    for element = 1:(length(w.span_nodes)-1)
        push!(stiffness,Matrix(Diagonal([_element_value(k.EA,element),shear_stiffness,shear_stiffness,
            _element_value(k.GJ,element),_element_value(k.EI_out_of_plane,element),
            _element_value(k.EI_in_plane,element)])))
        m = _element_value(inertia.mass_per_length,element)
        Iα = _element_value(inertia.torsional_inertia_per_length,element)
        d = _element_value(get(inertia,:cg_offset_chord,0.0),element)
        m > 0 && Iα > m * d^2 || throw(ArgumentError(
            "Wing torsional inertia must exceed m*d^2 about the elastic axis"))
        skew = [0.0 0.0 d; 0.0 0.0 0.0; -d 0.0 0.0] # [ξ]×, ξ = (0, d, 0)
        J = Matrix(Diagonal([Iα,bending_rotary_inertia_fraction * Iα,Iα]))
        push!(inertias,[m * I(3) -m * skew; m * skew J])
    end
    return (; stiffness,inertia=inertias)
end

"""Build and initialize the unloaded nonlinear wing of a Xu or Bohnisch case.

The beam lies on the case's straight elastic axis. The case's stiffness-
proportional wing damping (C = β K) becomes AeroBeams Kelvin–Voigt damping
μ = β on the axial, torsion and bending strains, the same damping in the linear
limit; the shear strains, absent from the linear beam, are left undamped.
"""
function build_wing(reference::LinearCaseReferenceModel; time_vector=Float64.(reference.parameters.t),
    newton_maximum_iterations=35,newton_absolute_tolerance=1e-9,
    newton_relative_tolerance=1e-9,newton_display_iterations=false,
    tracking_time_steps=false)
    p,b = reference.parameters,reference.config.beam
    _check_time_vector(time_vector)
    damping = get(reference.case.wing,:damping,(;))
    iszero(get(damping,:mass_coefficient,0.0)) && iszero(get(damping,:global_mass_coefficient,0.0)) &&
        iszero(get(damping,:global_stiffness_coefficient,0.0)) ||
        throw(ArgumentError("Only stiffness-proportional wing damping maps to the nonlinear beam"))
    β = Float64(get(damping,:stiffness_coefficient,0.0))
    β >= 0 || throw(ArgumentError("The wing damping coefficient must be nonnegative"))
    sections = linear_case_wing_sections(reference; b.shear_stiffness,b.bending_rotary_inertia_fraction)
    nodes = p.span_nodes
    beam = AB.create_Beam(name=WING_NAME,
        length=p.span_length,
        nElements=p.Ne,
        normalizedNodalPositions=nodes ./ p.span_length,
        S=sections.stiffness,
        I=sections.inertia,
        μ=[β,0.0,0.0,β,β,β],
        p0=copy(CHANG_WING_P0),
        firstNodeOffset=[first(p.xle_distribution) + p.reference_axis_fraction * first(p.chord),0.0,0.0],
        surface=nothing)
    mass = sum(sections.inertia[e][1,1] * diff(nodes)[e] for e in eachindex(sections.inertia))
    metadata = (; wing=reference.config.model,mass_kg=mass,shear_stiffness=b.shear_stiffness,
        bending_rotary_inertia_fraction=b.bending_rotary_inertia_fraction,
        inertia_representation=:linear_case_sections,stiffness_representation=:linear_case_sections,
        section_frame="span, chord aft, down",global_frame="chord aft, span, up",
        structural_damping=iszero(β) ? :none : (; kelvin_voigt_s=β),
        comparison_note="Sections of the wing_propeller_aeroelastic case; AeroBeams elements differ from its consistent Euler–Bernoulli mass.")
    return _initialized_wing(beam,nodes; time_vector,newton_maximum_iterations,
        newton_absolute_tolerance,newton_relative_tolerance,newton_display_iterations,
        tracking_time_steps,metadata)
end

# Aerodynamic interface (AerodynamicInterface.jl): the blades of the linear case file.
_propeller_root_radius(reference::LinearCaseReferenceModel) = reference.parameters.root_radius_prop
_reference_label(reference::LinearCaseReferenceModel) =
    reference.config.model == :xu ? "Xu" : "Bohnisch"
