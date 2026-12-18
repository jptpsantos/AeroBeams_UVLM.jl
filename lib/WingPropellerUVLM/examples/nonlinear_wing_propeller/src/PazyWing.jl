# The Pazy wing as an AeroBeams beam in the coupling frame U (FORMULATION.md §13.3).
#
# AeroBeams.create_Pazy builds the wing upright in its frame A with the section
# axes (span, chord forward, up); pazy_aerobeams_coupled maps A to U with
# A_TO_UVLM. The shared wing adapter of this example uses U directly and the
# section axes b = (span, chord aft, down) of the Chang wing: a half turn about
# the span axis. The same beam is therefore rebuilt in U from the native section
# matrices, with the half turn Q = diag(1,-1,-1) applied to both 3-blocks. It
# changes only signs, so the stiffness, inertia and stations are exact, and the
# rebuilt beam differs from the native one by a rigid rotation only.

# AeroBeams Pazy frame A -> U: U-x = -A-y (downstream), U-y = A-z (span), U-z = -A-x (up).
const PAZY_A_TO_U = [0.0 -1.0 0.0; 0.0 0.0 1.0; -1.0 0.0 0.0]
const PAZY_TO_COUPLING_SECTION = Diagonal([1.0,-1.0,-1.0,1.0,-1.0,-1.0])

"""
    pazy_wing_sections(wing)

Native Pazy section matrices of `AeroBeams.create_Pazy` (straight wing; with
`wing.tip_rod` the rod inertia lumped at the tip node), per element, in the
coupling section axes (span, chord aft, down), with the nodal stations. The
inertia is the element's, so it includes any point inertia added to it.
"""
function pazy_wing_sections(wing)
    model,nElements,span,chord,referenceAxis = AB.create_Pazy(; mesh=wing.mesh,
        useAePW3Matrices=wing.use_aepw3_matrices,withWingtipRod=wing.tip_rod,beamWingtipRod=false,
        upright=true,pitchAngle=0.0,sweepAngle=0.0,airspeed=0.0,gravityVector=zeros(3),
        hasTipCorrection=false)
    length(model.beams) == 1 || error("Expected the single-beam Pazy model (lumped tip rod)")
    beam = model.beams[1]
    Q = PAZY_TO_COUPLING_SECTION
    sectionAxes = PAZY_A_TO_U * Matrix(beam.geometry.R0) * Diagonal([1.0,-1.0,-1.0])
    isapprox(sectionAxes,CHANG_WING_R0; atol=1e-12,rtol=0) ||
        error("Unexpected native Pazy section axes: the half-turn map no longer applies")
    stiffness = [Matrix(Q * Matrix(S) * Q) for S in beam.sectional.S]
    inertia = [Matrix(Q * Matrix(element.sectional.I) * Q) for element in beam.elements]
    normalizedNodes = copy(beam.discretization.normalizedNodalPositions)
    return (; stiffness,inertia,normalized_nodes=normalizedNodes,nodes=span .* normalizedNodes,
        span,chord,reference_axis=referenceAxis,n_elements=nElements)
end

"""Build and initialize the unloaded nonlinear Pazy wing in the coupling frame U.

The beam carries the native Pazy section matrices (`pazy_wing_sections`) on its
reference axis at x = 0. The rotor and nacelle are separate components.
"""
function build_wing(reference::PazyReferenceModel; time_vector=Float64.(reference.parameters.t),
    newton_maximum_iterations=35,newton_absolute_tolerance=1e-9,
    newton_relative_tolerance=1e-9,newton_display_iterations=false,
    tracking_time_steps=false)
    parameters = reference.parameters
    _check_time_vector(time_vector)
    sections = pazy_wing_sections(reference.config.wing)
    sections.n_elements == parameters.Ne && maximum(abs.(sections.nodes .- parameters.span_nodes)) <= 1e-12 ||
        error("Pazy section stations differ from the reference stations")
    referenceX = first(parameters.xle_distribution) +
                 reference.aerodynamic_options.elastic_axis_fraction * first(parameters.chord)
    beam = AB.create_Beam(name=WING_NAME,
        length=sections.span,
        nElements=sections.n_elements,
        normalizedNodalPositions=sections.normalized_nodes,
        S=sections.stiffness,
        I=sections.inertia,
        p0=copy(CHANG_WING_P0),
        firstNodeOffset=[referenceX,0.0,0.0],
        surface=nothing)
    widths = diff(sections.nodes)
    mass = sum(sections.inertia[e][1,1] * widths[e] for e in eachindex(sections.inertia))
    w = reference.config.wing
    metadata = (; wing=:pazy,mass_kg=mass,mesh=w.mesh,tip_rod=w.tip_rod,
        use_aepw3_matrices=w.use_aepw3_matrices,reference_axis_fraction=sections.reference_axis,
        inertia_representation=:native_pazy_sections,stiffness_representation=:native_pazy_sections,
        section_frame="span, chord aft, down",global_frame="chord aft, span, up",structural_damping=:none,
        comparison_note="create_Pazy section matrices rebuilt in U: the native beam up to a rigid rotation.")
    return _initialized_wing(beam,sections.nodes; time_vector,newton_maximum_iterations,
        newton_absolute_tolerance,newton_relative_tolerance,newton_display_iterations,
        tracking_time_steps,metadata)
end

"""
    beam_pylon_nacelle(reference, pylon)

The Pazy nacelle on a beam pylon (FORMULATION.md §13.5). The pylon beam runs from
the wing node to the hub; the nacelle rigid body (mass, inertia and rotor spin)
sits on the pylon node at its centre of mass, the end of the elastic pylon, and
the beam is stiffened from there to the hub. The body takes the nacelle's mass,
first moment and pitch/yaw inertia about the wing node minus those of the pylon
beam (`pylon.mass_per_length_kgpm`, `pylon.rotary_inertia_per_length`), so the
totals are those of the rigid-pylon nacelle. The default EI gives the body on a
massless cantilever the rigid-pylon frequency sqrt(K/I_P); the mount damping
ratio ζ becomes Kelvin–Voigt damping μ = 2ζ/ω of the pylon beam.
"""
function beam_pylon_nacelle(reference::PazyReferenceModel,pylon)
    n = reference.config.nacelle
    iszero(n.pivot_from_ea_m) || throw(ArgumentError(
        "The beam pylon starts at the wing node: set nacelle.pivot_from_ea_m = 0"))
    L = reference.parameters.L_pylon
    L > 0 || throw(ArgumentError("The hub must lie upstream of the wing node (hub_from_pivot_m < 0)"))
    mass,firstMoment,inertia = n.mass_kg,n.first_moment_kgm,n.pitch_yaw_inertia_kgm2
    spin = n.spin_inertia_kgm2
    massPerLength = Float64(pylon.mass_per_length_kgpm)
    rotaryInertia = Float64(pylon.rotary_inertia_per_length)
    massPerLength >= 0 && rotaryInertia >= 0 ||
        throw(ArgumentError("Pylon mass and rotary inertia per length must be nonnegative"))
    # s = distance along the pylon from the wing node (s = -x, upstream).
    bodyMass = mass - massPerLength * L
    bodyMass > 0 || throw(ArgumentError("The pylon beam is heavier than the nacelle"))
    bodyStation = (-firstMoment - massPerLength * L^2 / 2) / bodyMass
    0 < bodyStation < L || throw(ArgumentError(
        "The nacelle centre of mass must lie between the wing node and the hub"))
    bodyInertia = inertia - massPerLength * L^3 / 3 - rotaryInertia * L - bodyMass * bodyStation^2
    # Rigid body with the rotor's axial inertia: J_t >= J_x/2 (as TipRotor checks).
    bodyInertia >= spin / 2 - 1e-12 * spin || throw(ArgumentError(
        "The nacelle body would have a transverse inertia below half its spin inertia: " *
        "reduce the pylon mass or raise the nacelle inertia"))
    # Massless cantilever of length a with the body at its end: dofs (w, θ),
    # stiffness EI*k and mass diag(m_b, J_t); EI*λ1 is the lowest ω^2.
    a = bodyStation
    k = [12 / a^3 -6 / a^2; -6 / a^2 4 / a]
    scale = Diagonal(1 ./ sqrt.([bodyMass,bodyInertia]))
    λ = minimum(eigvals(Symmetric(scale * k * scale)))
    ωPitch = sqrt(n.pitch_stiffness_nm_per_rad / inertia)
    ωYaw = sqrt(n.yaw_stiffness_nm_per_rad / inertia)
    return (; length=L,body_station=bodyStation,body_mass=bodyMass,
        body_inertia_tensor=Matrix(Diagonal([spin,bodyInertia,bodyInertia])),spin_inertia=spin,
        EI_pitch=ωPitch^2 / λ,EI_yaw=ωYaw^2 / λ,damping=2n.damping_ratio / ωPitch,
        mass_per_length=massPerLength,rotary_inertia_per_length=rotaryInertia)
end
