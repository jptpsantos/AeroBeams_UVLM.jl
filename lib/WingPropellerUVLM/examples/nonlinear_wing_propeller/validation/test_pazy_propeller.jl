using Test,LinearAlgebra
include(joinpath(@__DIR__,"..","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
const CA = NonlinearWingPropeller

# Pazy wing with one windmilling propeller: the Bohnisch-type reference rotor and
# Xu's rotor scaled to the Pazy (FORMULATION.md §13; src/PazyRotor.jl).

const PAZY_DEFAULTS = reference_parameters(:pazy)
# Xu's rotor, scaled, at the fixed pitch of Xu's advance ratio (J held as the airspeed changes).
const PAZY_XU = merge(PAZY_DEFAULTS,(propeller=merge(PAZY_DEFAULTS.propeller,
    (design=:xu_scaled,operation=:constant_pitch)),nacelle=merge(PAZY_DEFAULTS.nacelle,(model=:xu_scaled,))))

function pazy_small(support; duration=0.0015,impulse=0.25,interaction=true,propeller=(;))
    c = reference_parameters(:pazy; support,initialization_mode=:unloaded)
    return merge(c,(
        propeller=merge(c.propeller,propeller),
        simulation=merge(c.simulation,(end_time_s=duration,interaction_on=interaction)),
        excitation=merge(c.excitation,(impulse_magnitude_nm=impulse,impulse_start_s=0.0,
            impulse_duration_s=0.001)),
        solver=merge(c.solver,(progress_frequency=1000,)),
        output=merge(c.output,(write_results=false,plot_results=false))))
end

@testset "Similarity scaling of Xu's propeller" begin
    s = PAZY_XU.scaling
    parent = xu_parent_data()
    raw = scale_xu_propeller(; length_scale=s.length_scale,velocity_scale=s.velocity_scale,
        density_scale=s.density_scale,rigid_body_correction=false)
    λL,λV,λρ = s.length_scale,s.velocity_scale,s.density_scale
    @test raw.propeller.radius_m ≈ λL * parent.radius_m
    @test raw.nacelle.mass_kg ≈ λρ * λL^3 * parent.nacelle_mass_kg
    @test raw.nacelle.first_moment_kgm ≈ λρ * λL^4 * parent.first_moment_kgm
    @test raw.nacelle.pitch_yaw_inertia_kgm2 ≈ λρ * λL^5 * parent.pitch_yaw_inertia_kgm2
    @test raw.nacelle.mounting_frequency_hz ≈ λV / λL * parent.mounting_frequency_hz
    @test raw.flow.freestream_speed_mps ≈ 42.35
    @test raw.flow.air_density_kgpm3 ≈ 1.225
    # Every whirl-flutter group is invariant under the scaling.
    parentGroups = propeller_similarity_groups(
        (; radius_m=parent.radius_m,advance_ratio=parent.advance_ratio),
        (; mass_kg=parent.nacelle_mass_kg,first_moment_kgm=parent.first_moment_kgm,
            pitch_yaw_inertia_kgm2=parent.pitch_yaw_inertia_kgm2,spin_inertia_kgm2=parent.spin_inertia_kgm2,
            mounting_frequency_hz=parent.mounting_frequency_hz,hub_from_pivot_m=parent.hub_from_pivot_m),
        (; freestream_speed_mps=parent.freestream_speed_mps,air_density_kgpm3=parent.air_density_kgpm3))
    scaledGroups = propeller_similarity_groups(raw.propeller,raw.nacelle,raw.flow)
    for name in keys(parentGroups)
        @test getproperty(scaledGroups,name) ≈ getproperty(parentGroups,name) rtol = 1e-12
    end
    # The rigid-body correction: transverse inertia about the centre of mass = I_x/2.
    corrected = scale_xu_propeller(; length_scale=λL,velocity_scale=λV,density_scale=λρ)
    n = corrected.nacelle
    @test n.pitch_yaw_inertia_kgm2 - n.first_moment_kgm^2 / n.mass_kg ≈ n.spin_inertia_kgm2 / 2
    @test 0 < n.inertia_correction_kgm2 < 0.01 * n.pitch_yaw_inertia_kgm2
    @test n.pitch_stiffness_nm_per_rad ≈ n.pitch_yaw_inertia_kgm2 * (2pi * n.mounting_frequency_hz)^2
end

@testset "Resolved Pazy reference and windmilling blades (Xu-scaled rotor)" begin
    reference = build_pazy_reference(PAZY_XU)
    p,c = reference.parameters,reference.config
    @test p.prop_attach_nodes == [5]
    @test p.propeller_span_positions[1] ≈ 0.153
    @test p.R_prop ≈ 0.762 * 0.55 / 5.7
    @test p.root_radius_prop ≈ 0.125 * 0.55 / 5.7
    @test p.Nb_prop == 3
    @test p.beta75_deg ≈ windmilling_beta75_deg(1.96)
    @test p.Ω ≈ pi * p.Vinf / (1.96 * p.R_prop)
    @test p.dt[1] * p.Ω ≈ deg2rad(5.0)
    @test p.L_pylon ≈ 1.16 * 0.55 / 5.7
    # Windmilling: every blade station lies along the undisturbed inflow.
    radii = range(p.root_radius_prop,p.R_prop; length=p.ns_prop + 1)
    @test p.blade_twists_prop .+ pi / 2 ≈ atan.(p.Vinf ./ (p.Ω .* radii))
    # The disk stays clear of the root (wing image) and of the tip.
    @test p.propeller_span_positions[1] - p.R_prop > 0
    @test p.propeller_span_positions[1] + p.R_prop < p.span_length
    # A given mass scales the first moment and inertias left as nothing.
    heavier = merge(PAZY_XU,(nacelle=merge(PAZY_XU.nacelle,(mass_kg=2c.nacelle.mass_kg,)),))
    n2 = resolve_pazy_config(heavier).nacelle
    @test n2.first_moment_kgm / n2.mass_kg ≈ c.nacelle.first_moment_kgm / c.nacelle.mass_kg
    @test n2.pitch_yaw_inertia_kgm2 ≈ 2c.nacelle.pitch_yaw_inertia_kgm2
    @test n2.spin_inertia_kgm2 ≈ 2c.nacelle.spin_inertia_kgm2
    @test n2.mounting_frequency_hz == c.nacelle.mounting_frequency_hz
    @test_throws ArgumentError create_NonlinearWingPropellerProblem(merge(PAZY_DEFAULTS,
        (solver=merge(PAZY_DEFAULTS.solver,(support=:reduced,)),)))
end

@testset "Bohnisch-type Pazy rotor: constant rpm and constant pitch" begin
    with(group) = merge(PAZY_DEFAULTS,(propeller=merge(PAZY_DEFAULTS.propeller,group),))
    at(config,speed) = merge(config,(simulation=merge(config.simulation,(freestream_speed_mps=speed,)),))
    p = build_pazy_reference(PAZY_DEFAULTS).parameters
    @test p.Nb_prop == 4 && p.R_prop ≈ 3 * 0.0254
    @test p.c_prop ≈ 0.3p.R_prop && p.root_radius_prop ≈ 0.2p.R_prop
    @test p.Vinf == 40.0 && p.rotation_rpm ≈ 8000.0
    @test p.advance_ratio ≈ 40.0 / (8000.0 / 60 * 6 * 0.0254)
    # Bohnisch's twist about the trimmed blade angle at 0.75R.
    fractions = range(0.2,1.0; length=p.ns_prop + 1)
    @test rad2deg.(p.blade_twists_prop) .+ 90 .- p.beta75_deg ≈ CA.UVLM.get_twist_deg.(collect(fractions))
    c = resolve_pazy_config(PAZY_DEFAULTS)
    numerics = pazy_rotor_numerics(c)
    @test p.beta75_deg ≈ windmilling_beta75_deg(c.propeller,numerics,p.advance_ratio)
    @test windmilling_advance_ratio(c.propeller,numerics,p.beta75_deg) ≈ p.advance_ratio
    # Constant rpm: the rpm is held and the windmilling blade angle grows with J.
    slow,fast = build_pazy_reference(at(PAZY_DEFAULTS,30.0)).parameters,
        build_pazy_reference(at(PAZY_DEFAULTS,60.0)).parameters
    @test slow.rotation_rpm ≈ 8000.0 && fast.rotation_rpm ≈ 8000.0
    @test slow.beta75_deg < p.beta75_deg < fast.beta75_deg
    # Constant pitch: the default blade angle windmills at the reference point, and the
    # rotor keeps that advance ratio, so the rpm is proportional to the airspeed.
    fixedPitch = with((; operation=:constant_pitch))
    q = build_pazy_reference(fixedPitch).parameters
    @test q.beta75_deg ≈ p.beta75_deg
    @test q.rotation_rpm ≈ 8000.0 rtol = 1e-9
    q60 = build_pazy_reference(at(fixedPitch,60.0)).parameters
    @test q60.beta75_deg == q.beta75_deg
    @test q60.rotation_rpm ≈ 1.5 * 8000.0 rtol = 1e-9
    # Other blade counts: the trim table must hold that rotor, or the blade angle is given.
    threeBlades = with((; blades=3,beta75_deg=40.0))
    @test build_pazy_reference(threeBlades).parameters.Nb_prop == 3
    @test_throws ArgumentError build_pazy_reference(with((; blades=7)))
    @test_throws ArgumentError build_pazy_reference(with((; operation=:constant_speed)))
    # The trim belongs to its discretization: another azimuth step has no table.
    @test_throws ArgumentError build_pazy_reference(merge(PAZY_DEFAULTS,
        (simulation=merge(PAZY_DEFAULTS.simulation,(azimuth_step_deg=2.5,)),)))
    # Interpolation of the offset from the helix: the table rows are reproduced and
    # the inverse returns the advance ratio.
    for row in pazy_windmilling_table(pazy_trim_key(c.propeller,numerics))
        @test windmilling_beta75_deg(c.propeller,numerics,row.advance_ratio) ≈ row.beta75_deg
        @test windmilling_advance_ratio(c.propeller,numerics,row.beta75_deg) ≈ row.advance_ratio rtol = 1e-9
    end
    @test windmilling_advance_ratio(c.propeller,numerics,41.0) > windmilling_advance_ratio(c.propeller,numerics,40.0)
end

@testset "Practical Pazy rotor (configuration B)" begin
    practical(group=(;)) = merge(PAZY_DEFAULTS,(propeller=merge(PAZY_DEFAULTS.propeller,
        merge((; design=:practical_blade),group)),))
    at(config,speed) = merge(config,(simulation=merge(config.simulation,(freestream_speed_mps=speed,)),))
    c = resolve_pazy_config(practical((; operation=:constant_pitch)))
    pr,R = c.propeller,c.propeller.radius_m
    @test pr.blades == 3 && R ≈ 3 * 0.0254
    @test pr.chord_m ≈ 0.17R && pr.root_radius_m ≈ 0.15R && pr.pitch_over_diameter == 2.0
    # Blade as built: the helix of P/D, tan(beta) r = P/(2π) at every station.
    β75 = practical_design_beta75_deg(pr)
    @test β75 ≈ atand(2.0 / (0.75pi))
    @test pr.beta75_deg ≈ β75
    x = range(0.15,1.0; length=pr.radial_panels + 1)
    β = rad2deg.(pazy_blade_grid_angles(pr,x,β75)) .+ 90
    @test tand.(β) .* x ≈ fill(2.0 / pi,length(x))
    # A collective pitch turns the whole blade.
    @test rad2deg.(pazy_blade_grid_angles(pr,x,β75 + 3.0)) .+ 90 ≈ β .+ 3.0
    # Fixed pitch: J0 and beta75 stay, the rpm follows the airspeed.
    p40 = build_pazy_reference(at(practical((; operation=:constant_pitch)),40.0)).parameters
    p60 = build_pazy_reference(at(practical((; operation=:constant_pitch)),60.0)).parameters
    @test p40.advance_ratio ≈ windmilling_advance_ratio(pr,pazy_rotor_numerics(c),β75)
    @test p60.advance_ratio == p40.advance_ratio && p60.beta75_deg == p40.beta75_deg
    @test p60.rotation_rpm ≈ 1.5p40.rotation_rpm rtol = 1e-12
    # The practical rotor runs at constant pitch by default.
    @test resolve_pazy_config(practical()).propeller.operation == :constant_pitch
    @test resolve_pazy_config(PAZY_DEFAULTS).propeller.operation == :constant_rpm
    # Constant rpm: the rpm is held and the collective is trimmed.
    q30 = build_pazy_reference(at(practical((; operation=:constant_rpm)),30.0)).parameters
    q60 = build_pazy_reference(at(practical((; operation=:constant_rpm)),60.0)).parameters
    @test q30.rotation_rpm ≈ 8000.0 && q60.rotation_rpm ≈ 8000.0
    @test q30.beta75_deg < q60.beta75_deg
    @test_throws ArgumentError resolve_pazy_config(merge(PAZY_DEFAULTS,(propeller=merge(PAZY_DEFAULTS.propeller,
        (pitch_over_diameter=1.5,)),)))
    # Component nacelle (dev/pazy_propeller README part 2: 41.5 g powered, 21.5 g unpowered).
    n = c.nacelle
    @test n.model == :components
    parts = n.components
    @test n.mass_kg ≈ sum(q.mass_kg for q in parts) ≈ 0.0415
    @test n.first_moment_kgm ≈ sum(q.mass_kg * q.x_from_pivot_m for q in parts)
    @test n.first_moment_kgm ≈ -2.87e-3 rtol = 2e-3
    @test n.pitch_yaw_inertia_kgm2 ≈ 2.20e-4 rtol = 2e-3
    rotor = first(parts)
    @test rotor.spin_inertia_kgm2 ≈ 0.21 * 0.0055 * R^2
    @test n.spin_inertia_kgm2 ≈ rotor.spin_inertia_kgm2 + PAZY_NACELLE_PARTS.motor_bell_spin_inertia_kgm2
    @test n.pitch_yaw_inertia_kgm2 - n.first_moment_kgm^2 / n.mass_kg >= n.spin_inertia_kgm2 / 2
    unpowered = resolve_pazy_config(merge(practical(),(nacelle=merge(PAZY_DEFAULTS.nacelle,(drive=:unpowered,)),))).nacelle
    @test unpowered.mass_kg ≈ 0.0215 && unpowered.motor_mass_kg == 0.0
end

@testset "Mount, pulse and isolated whirl screening" begin
    withNacelle(config,group) = merge(config,(nacelle=merge(config.nacelle,group),))
    withRotor(design,operation=nothing) =
        merge(PAZY_DEFAULTS,(propeller=merge(PAZY_DEFAULTS.propeller,(; design,operation)),))
    c = resolve_pazy_config(PAZY_DEFAULTS)
    n = c.nacelle
    # Default mount stiffness of each design: isolated whirl at 90 m/s with its default
    # operation. Classical propeller whirl flutter is a backward whirl (against the spin).
    @test n.stiffness_ratio == 1.0 && !n.locked
    @test PAZY_MOUNT_STIFFNESS_NM_PER_RAD == (bohnisch_blade=4.72,practical_blade=9.91)
    stiffB = 3.632 # Practical rotor at constant rpm: whirl at 90 m/s.
    for (config,K,frequency) in ((PAZY_DEFAULTS,4.72,4.87),(withRotor(:practical_blade),9.91,25.59),
            (withNacelle(withRotor(:practical_blade,:constant_rpm),
                (; pitch_stiffness_nm_per_rad=stiffB,yaw_stiffness_nm_per_rad=stiffB)),stiffB,9.70))
        r = resolve_pazy_config(config)
        q = r.nacelle
        @test q.pitch_stiffness_nm_per_rad == q.yaw_stiffness_nm_per_rad == K
        @test q.mounting_frequency_hz ≈ sqrt(K / q.pitch_yaw_inertia_kgm2) / 2pi
        w = isolated_whirl_speed(r,q.mounting_frequency_hz; speeds=10.0:0.5:120.0)
        @test w.direction == :backward
        @test w.speed ≈ 90.0 atol = 0.1
        @test w.frequency_hz ≈ frequency atol = 0.05
        # Just past the crossing. The benchmark's slow whirl (4.9 Hz) turns into a nearly
        # static nacelle divergence above about 93 m/s, where a direction is not defined.
        @test isolated_whirl_mode(r,q.mounting_frequency_hz,91.0).direction == :backward
        # The inverse screening recovers the mount of a whirl speed.
        @test mount_frequency_for_whirl_speed(r,w.speed) ≈ q.mounting_frequency_hz rtol = 1e-3
    end
    # A softer mount whirls at a lower airspeed (README table: 2.665 N m/rad, 60 m/s).
    soft = resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; pitch_stiffness_nm_per_rad=2.665,
        yaw_stiffness_nm_per_rad=2.665)))
    @test isolated_whirl_speed(soft,soft.nacelle.mounting_frequency_hz).speed ≈ 60.0 atol = 0.05
    # A frequency sets the stiffness left as nothing; stiffness_ratio scales the result.
    f12 = resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; mounting_frequency_hz=12.0))).nacelle
    @test f12.pitch_stiffness_nm_per_rad ≈ n.pitch_yaw_inertia_kgm2 * (2pi * 12.0)^2
    given = resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; pitch_stiffness_nm_per_rad=5.0,
        yaw_stiffness_nm_per_rad=6.0,stiffness_ratio=0.5))).nacelle
    @test given.pitch_stiffness_nm_per_rad == 2.5 && given.yaw_stiffness_nm_per_rad == 3.0
    double = resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; stiffness_ratio=2.0)))
    @test double.nacelle.pitch_stiffness_nm_per_rad ≈ 2n.pitch_stiffness_nm_per_rad
    @test double.nacelle.mounting_frequency_hz ≈ sqrt(2) * n.mounting_frequency_hz
    @test resolve_pazy_config(PAZY_XU).nacelle.mounting_frequency_hz ≈ 39.9 rtol = 2e-3
    @test_throws ArgumentError resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; stiffness_ratio=0.0)))
    @test_throws ArgumentError resolve_pazy_config(withNacelle(PAZY_DEFAULTS,(; locked=:yes)))
    # The default pulse scales with the mount: a sixth of its period, K * 0.6 deg.
    for r in (c,double)
        x,q = r.excitation,r.nacelle
        @test x.impulse_duration_s ≈ 1 / (6q.mounting_frequency_hz)
        @test x.impulse_magnitude_nm ≈ q.pitch_stiffness_nm_per_rad * deg2rad(0.6)
    end
    # Gyroscopic whirl without aerodynamics: I_P ω² ∓ H ω − K = 0.
    g = gyroscopic_whirl_frequencies(c,12.0,40.0)
    H = n.spin_inertia_kgm2 * 2pi * 8000 / 60
    for (ω,sign) in ((2pi * g.backward_hz,1),(2pi * g.forward_hz,-1))
        @test n.pitch_yaw_inertia_kgm2 * ω^2 + sign * H * ω - n.pitch_yaw_inertia_kgm2 * (2pi * 12.0)^2 ≈ 0 atol = 1e-10
    end
    @test g.gyroscopic_ratio ≈ H / (n.pitch_yaw_inertia_kgm2 * 2pi * 12.0)
    # Isolated whirl: a softer mount whirls at a lower airspeed; the inverse recovers the mount.
    w12,w20 = isolated_whirl_speed(c,12.0),isolated_whirl_speed(c,20.0)
    @test w12.speed < w20.speed < 120
    # The Xu-scaled mount frequency whirls near the top of the trim table (J = 6, 122 m/s).
    @test isolated_whirl_speed(c,39.9).speed ≈ 114.25 atol = 0.05
    @test mount_frequency_for_whirl_speed(c,w20.speed) ≈ 20.0 rtol = 1e-3
end

@testset "Bohnisch nacelle procedure" begin
    # Bohnisch's own rotor and motor give the tabulated 2.38 and 4.85 kg m².
    b = bohnisch_nacelle(0.9; rotor_mass_kg=8.8,motor_mass_kg=25.0,hub_from_pivot_m=-0.4,
        motor_cg_from_pivot_m=-0.3)
    @test b.spin_inertia_kgm2 ≈ 2.38 rtol = 2e-3
    @test b.pitch_yaw_inertia_kgm2 ≈ 4.85 rtol = 1e-3
    @test b.mass_kg ≈ 33.8 && b.first_moment_kgm ≈ 8.8 * -0.4 + 25.0 * -0.3
    # Pazy default: Bohnisch's masses scaled by (R/0.9 m)^3, hub 45 mm ahead of the leading edge.
    c = resolve_pazy_config(PAZY_DEFAULTS)
    n,R = c.nacelle,c.propeller.radius_m
    @test n.model == :bohnisch_masses
    @test n.rotor_mass_kg ≈ 8.8 * (R / 0.9)^3 && n.motor_mass_kg ≈ 25.0 * (R / 0.9)^3
    @test n.hub_from_pivot_m ≈ -(0.046 + 0.045) atol = 2e-4
    @test n.motor_cg_from_pivot_m ≈ 0.75n.hub_from_pivot_m
    @test n.spin_inertia_kgm2 ≈ n.rotor_mass_kg * R^2 / 3
    @test n.pitch_yaw_inertia_kgm2 ≈ n.spin_inertia_kgm2 / 2 + n.rotor_mass_kg * n.hub_from_pivot_m^2 +
                                     n.motor_mass_kg * n.motor_cg_from_pivot_m^2
    # A rigid body that contains the rotor: transverse inertia about the centre of mass >= I_x/2.
    @test n.pitch_yaw_inertia_kgm2 - n.first_moment_kgm^2 / n.mass_kg >= n.spin_inertia_kgm2 / 2
    @test n.pitch_stiffness_nm_per_rad ≈ n.pitch_yaw_inertia_kgm2 * (2pi * n.mounting_frequency_hz)^2
end

@testset "Pazy beam rebuilt in the coupling frame" begin
    reference = build_pazy_reference(PAZY_DEFAULTS)
    wing = build_wing(reference)
    @test wing.wing_node_count == 16
    @test wing.metadata.mass_kg ≈ 0.3566 rtol = 1e-3
    frequencies(model) = begin
        e = CA.AB.create_EigenProblem(model=deepcopy(model),systemSolver=CA.AB.create_LinearSolver(),
            eigenmethod=:fulldecomp)
        CA.AB.solve!(e)
        sort(imag.(filter(λ -> imag(λ) > 2pi * 0.01,e.eigensolution.λ)))[1:6] ./ (2pi)
    end
    # The native create_Pazy beam, without its strip-theory surface.
    native, = CA.AB.create_Pazy(; withWingtipRod=true,upright=true,gravityVector=zeros(3),
        hasTipCorrection=false)
    beam = native.beams[1]
    beam.attachments.surface = nothing
    elements = CA.AB.create_beam_elements(beam.geometry,beam.sectional,beam.discretization,
        beam.hinges,beam.attachments)
    for (element,original) in zip(elements,beam.elements)
        element.sectional = original.sectional
    end
    beam.elements = elements
    CA.AB.update_model_BCs!(native; BCs=copy(native.BCs))
    @test frequencies(wing.problem.model) ≈ frequencies(native) rtol = 1e-8
end

@testset "Pazy nacelle supports" begin
    reference = build_pazy_reference(PAZY_DEFAULTS)
    n = reference.config.nacelle
    q = rigid_pylon_properties(reference)
    @test q.mass == n.mass_kg && q.first_moment == n.first_moment_kgm && q.inertia == n.pitch_yaw_inertia_kgm2
    @test sqrt(q.pitch_stiffness / q.inertia) / 2pi ≈ n.mounting_frequency_hz
    rotor = rigid_pylon_rotor(CA.rigid_pylon_reference(reference,nothing),1,nothing)
    @test rotor.attachment_node == 5
    @test rotor.h ≈ n.spin_inertia_kgm2 * reference.parameters.Ω
    # Beam pylon: pylon beam + nacelle body carry the rigid nacelle's totals.
    # The default body sits at J_t = I_x/2, so a massive pylon needs a larger I_P.
    @test_throws ArgumentError beam_pylon_nacelle(reference,
        merge(PAZY_DEFAULTS.pylon,(mass_per_length_kgpm=0.05,)))
    heavier = build_pazy_reference(merge(PAZY_DEFAULTS,(nacelle=merge(PAZY_DEFAULTS.nacelle,
        (pitch_yaw_inertia_kgm2=1.2n.pitch_yaw_inertia_kgm2,)),)))
    for (μ,ι,r) in ((0.0,0.0,reference),(0.05,1e-7,heavier))
        n = r.config.nacelle
        pylon = merge(PAZY_DEFAULTS.pylon,(mass_per_length_kgpm=μ,rotary_inertia_per_length=ι))
        body = beam_pylon_nacelle(r,pylon)
        L,s = body.length,body.body_station
        @test body.body_mass + μ * L ≈ n.mass_kg
        @test -(body.body_mass * s + μ * L^2 / 2) ≈ n.first_moment_kgm
        @test body.body_inertia_tensor[2,2] + body.body_mass * s^2 + μ * L^3 / 3 + ι * L ≈ n.pitch_yaw_inertia_kgm2
        # Body on a massless cantilever of length s: lowest frequency = mount frequency.
        k = body.EI_pitch .* [12 / s^3 -6 / s^2; -6 / s^2 4 / s]
        m = Diagonal([body.body_mass,body.body_inertia_tensor[2,2]])
        @test sqrt(minimum(eigvals(k,Matrix(m)))) / 2pi ≈ n.mounting_frequency_hz
        @test body.damping ≈ 2n.damping_ratio / (2pi * n.mounting_frequency_hz)
    end
end

@testset "Pazy wing–propeller responses" begin
    for support in (:rigid_pylon,:beam_pylon)
        cp = create_NonlinearWingPropellerProblem(pazy_small(support))
        # The hub sits one pylon length upstream of wing node 5 (y = 0.153 m). The
        # beam-pylon hub is a node of the initialized beam (Newton tolerance 1e-9).
        _,geometry = CA._aero_geometry(cp,cp.eta,0.0)
        @test geometry.hubs[1] ≈ [-cp.reference.parameters.L_pylon,0.153,0.0] atol = (support == :beam_pylon ? 1e-9 : 1e-12)
        solve!(cp)
        s = cp.config.solver
        @test cp.completed
        @test all(isfinite,cp.results[:node_positions])
        @test maximum(cp.results[:geometry_residual]) <= s.geometry_tolerance
        @test maximum(cp.results[:load_residual]) <= s.load_tolerance
        @test maximum(cp.results[:mechanical_residual]) <= s.coupled_equilibrium_tolerance
        @test cp.aerodynamic.state.stepIndex == length(cp.time)
        @test maximum(abs,cp.results[:rotor_angles][1,:]) > 0
        if support == :beam_pylon
            @test cp.wing.pylon_body_nodes != cp.wing.pylon_tip_nodes
            @test cp.rotors[1] isa TipRotor && cp.rotors[1].attachment_node == cp.wing.pylon_body_nodes[1]
        else
            @test cp.rotors[1] isa ReducedRotor
        end
    end
    # Locked nacelle: no mount rotation; the pulse pitches the wing node instead.
    lock(c) = merge(c,(nacelle=merge(c.nacelle,(; locked=true)),))
    held = solve!(create_NonlinearWingPropellerProblem(lock(pazy_small(:rigid_pylon))))
    unforced = solve!(create_NonlinearWingPropellerProblem(lock(pazy_small(:rigid_pylon; impulse=0.0))))
    @test held.completed && all(iszero,held.results[:rotor_angles])
    @test maximum(abs,held.results[:tip_twist_rad] .- unforced.results[:tip_twist_rad]) > 0
    @test all(isfinite,held.results[:shaft_torque_nm])
    @test_throws ArgumentError create_NonlinearWingPropellerProblem(lock(pazy_small(:beam_pylon)))
    # Windmilling: without the wing upwash the blades carry almost no load. The
    # panels keep a small incidence (beta(r) is exact at the panel edges only).
    xu = (; design=:xu_scaled,operation=:constant_pitch)
    windmilling = solve!(create_NonlinearWingPropellerProblem(pazy_small(:rigid_pylon; impulse=0.0,
        interaction=false,propeller=xu)))
    pitched = solve!(create_NonlinearWingPropellerProblem(pazy_small(:rigid_pylon; impulse=0.0,
        interaction=false,propeller=merge(xu,(beta75_deg=35.0,advance_ratio=1.96)))))
    thrust(cp) = maximum(abs,cp.results[:hub_forces][1,1,2:end])
    println("Isolated rotor axial force: windmilling ",thrust(windmilling)," N, beta75 = 35 deg ",
        thrust(pitched)," N")
    @test thrust(windmilling) < 0.1 * thrust(pitched)
end
