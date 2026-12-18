# Pazy wing with one windmilling propeller (AeroBeams beam + UVLM): reference settings.
# The main parameters can be changed in run_case.jl (caseName = :pazy) without editing this file.
# Lengths are in metres, time in seconds, angles in degrees, masses in kg, moments in N m.
# nothing selects the value of the rotor design (group 3), of Xu's case
# (wing_propeller_aeroelastic/cases/xu_case.jl) scaled by the factors of group 2 for the
# nacelle and mount, or the automatic value explained below.
# README.md lists the resolved values; the settings file of each run repeats them.

# Return a fresh set of editable defaults for the Pazy wing–propeller case.
# support:
#   :rigid_pylon rigid nacelle on pitch/yaw springs at a pivot (Xu's mount)
#   :beam_pylon  pylon modelled as an AeroBeams beam; nacelle body at its centre of mass
# initialization_mode: :mean_equilibrium (loaded wing) or :unloaded
function pazy_case_defaults(; support=:rigid_pylon,initialization_mode=:mean_equilibrium)
    model = :pazy

    # 1. Pazy wing: native AeroBeams sections (create_Pazy, straight wing) and UVLM mesh
    wing = (
        mesh=:nominal,# :nominal (nodes at the ribs) or :refined.
        tip_rod=true,# Tip rod inertia lumped at the tip node, as create_Pazy.
        use_aepw3_matrices=false,# AePW3 section matrices (nominal mesh only).
        symmetric=true,# Wing image across the root (tunnel wall); the rotor is not mirrored.
        spanwise_panels=16,
        chordwise_panels=4
    )

    # 2. Similarity scaling from Xu's case (README.md; FORMULATION.md, Section 13): nacelle,
    # mount and the :xu_scaled rotor
    scaling = (
        length_scale=0.55 / 5.7,# Pazy semispan over Xu's; also matches the mean chord.
        velocity_scale=0.55,# Xu's 77 m/s -> 42.35 m/s; frequencies scale with velocity/length.
        density_scale=1.225 / 0.962870,# Tunnel air at sea level over Xu's flight density.
        rigid_body_correction=true # Nacelle transverse inertia about its centre of mass >= spin inertia/2.
    )

    # 3. Propeller (src/PazyRotor.jl). nothing: the value of the selected design.
    propeller = (
        # :bohnisch_blade: research benchmark (configuration A). 6 in rotor with Bohnisch's
        #   blade, constant chord c/R = 0.3 and linear twist (-30 deg per unit r/R),
        #   blade root at 0.2R (spinner), 4 blades.
        # :practical_blade: practical rotor (configuration B). 6 in fixed-pitch rotor in
        #   the range of small commercial propellers: 3 blades, chord c/R = 0.17, root
        #   0.15R, helical blade of geometric pitch P/D = 2.0 (6x12 in).
        # :xu_scaled: Xu's rotor scaled by group 2 (3 blades, constant geometric pitch).
        # A new blade (count, chord, root, P/D, panels) needs run_windmilling_trim.jl.
        design=:bohnisch_blade,
        blades=nothing,# Any number; nothing: 4 (:bohnisch_blade) or 3.
        radius_m=nothing,# 0.0762 m (6 in) or 0.0735 m (:xu_scaled).
        root_radius_m=nothing,# 0.2R, 0.15R or 0.164R.
        chord_m=nothing,# Constant blade chord: 0.3R (22.9 mm), 0.17R (13.0 mm) or 0.123R (9.1 mm).
        pitch_over_diameter=nothing,# :practical_blade only: geometric pitch P/D; nothing: 2.0.
        radial_panels=6,
        chordwise_panels=2,
        # One entry per propeller: 0 = wing root, 1 = wing tip. The nearest
        # structural node is used. nothing: Xu's station 1.6/5.7 (node 5, y = 0.153 m).
        attachment_eta=nothing,
        # Windmilling rotor:
        # :constant_rpm   constant-speed propeller, as Bohnisch's at 2,500 rpm: the rpm is
        #                 the same at every airspeed, J = V/(nD) grows with the airspeed,
        #                 and beta75 (a collective pitch on the fixed blade twist) is
        #                 trimmed to zero shaft torque at each airspeed.
        # :constant_pitch fixed-pitch propeller, as Xu's and Chang's: beta75 is held; the
        #                 rotor windmills at the advance ratio of zero torque, J0 (the rpm
        #                 of zero torque at the airspeed), and keeps J0 at every airspeed,
        #                 so the rpm is proportional to the airspeed.
        # nothing: :constant_rpm for :bohnisch_blade and :xu_scaled; :constant_pitch for
        # :practical_blade (at constant rpm its helical blade, twisted for J = 2, would need
        # a collective that pitches the root past 90 deg near the wing flutter speed).
        operation=nothing,
        # Held rpm (:constant_rpm), and with reference_speed_mps the operating point of
        # the default :bohnisch_blade :constant_pitch blade angle. nothing: 8,000 rpm
        # (J = V/(nD) = 1.97 at 40 m/s) or 8,816 rpm (:xu_scaled, J = 1.96 at 42.35 m/s).
        rpm=nothing,
        # Blade angle at 0.75R. :constant_rpm: nothing trims it at each airspeed; a number
        # holds it (no longer windmilling). :constant_pitch: nothing is, for
        # :practical_blade, the blade as built (the helix angle of P/D at 0.75R, no
        # collective); for :bohnisch_blade, the zero-torque angle at rpm and
        # reference_speed_mps (both operations then share that point).
        beta75_deg=nothing,
        # :constant_pitch only: nothing is the zero-torque advance ratio of beta75_deg;
        # a number holds that J = V/(nD) instead.
        advance_ratio=nothing,
        reference_speed_mps=nothing # nothing: 40 m/s or 42.35 m/s (:xu_scaled).
    )

    # 4. Nacelle and mount, used by both supports. One rigid body: rotor and motor.
    # :bohnisch_masses: Bohnisch's procedure (bohnisch_case.jl): the rotor and the motor
    #   are point masses on the shaft, the rotor at the hub; I_x = m_rotor R^2/3 (blades
    #   as slender rods from the axis), I_P = I_x/2 + m_rotor x_rotor^2 + m_motor x_motor^2
    #   about the pivot, S = m_rotor x_rotor + m_motor x_motor.
    # :components: point components with their own inertias (dev/pazy_propeller):
    #   rotor (I_x = 0.21 m R^2), 2204-class motor whose bell spins with the rotor, motor
    #   mount, fairing and the moving part of the pivot flexure (drive = :powered), or a
    #   bearing hub in place of the motor and mount (drive = :unpowered).
    # :xu_scaled: Xu's nacelle scaled by group 2. A given mass_kg also scales the first
    #   moment and the two inertias left as nothing (same centre of mass and radii of
    #   gyration).
    # A number in mass_kg, first_moment_kgm or an inertia replaces the computed value.
    # The mount frequency is kept unless a stiffness is given.
    nacelle = (
        # nothing: the nacelle of the rotor design, :bohnisch_masses (:bohnisch_blade),
        # :components (:practical_blade) or :xu_scaled (:xu_scaled).
        model=nothing,
        drive=:powered,# :components only: :powered (motor) or :unpowered (bearing hub).
        # nothing: :bohnisch_masses, Bohnisch's masses scaled by (R/0.9 m)^3, the same
        # material at the size of the rotor (5.34 g and 15.17 g for the 6 in rotor);
        # :components, the practical rotor (5.5 g) and a 2204-class motor (23 g).
        rotor_mass_kg=nothing,
        motor_mass_kg=nothing,
        # nothing: Bohnisch's ratio 0.3/0.4 of the hub distance from the pivot, or
        # (:components) 14 mm behind the hub.
        motor_cg_from_pivot_m=nothing,
        mass_kg=nothing,
        first_moment_kgm=nothing,# sum(m*x) about the pivot (negative upstream).
        pitch_yaw_inertia_kgm2=nothing,# About the pivot.
        spin_inertia_kgm2=nothing,# Spinning parts (rotor, motor bell): gyroscopic moment.
        # Mount (pitch and yaw springs), N m/rad. nothing: the default of the rotor design
        # (PAZY_MOUNT_STIFFNESS_NM_PER_RAD: 4.72 for :bohnisch_blade, 9.91 for
        # :practical_blade, isolated whirl at 90 m/s with their default operation); the
        # :xu_scaled nacelle keeps Xu's scaled 39.9 Hz. README.md, "Mount stiffness",
        # lists the isolated whirl-flutter speed of each stiffness.
        pitch_stiffness_nm_per_rad=nothing,
        yaw_stiffness_nm_per_rad=nothing,
        # A number replaces the default stiffness left as nothing: K = pitch_yaw_inertia_kgm2*(2*pi*f)^2.
        mounting_frequency_hz=nothing,
        # Multiplies the pitch and yaw stiffness (kappa = K/K_ref of a mount study).
        stiffness_ratio=1.0,
        # true: the nacelle is held rigidly on the wing node (:rigid_pylon only): no mount
        # rotation, the rotor inertia, spin and loads act on the wing. The pitch pulse
        # then acts on the wing node, sized from the unlocked mount.
        locked=false,
        damping_ratio=nothing,# nothing: 0.005 (Xu); the damping is 2*ratio*sqrt(K*I_P).
        pivot_from_ea_m=nothing,# Along the chord, + downstream; 0 is the beam reference axis.
        # Negative: upstream. nothing: :bohnisch_masses and :components, hub 45 mm ahead
        # of the leading edge (-91.0 mm with the pivot on the elastic axis); :xu_scaled,
        # -111.9 mm.
        hub_from_pivot_m=nothing
    )

    # 5. Flow and time grid
    simulation = (
        air_density_kgpm3=1.225,
        freestream_speed_mps=nothing,# nothing: propeller.reference_speed_mps (40 m/s).
        angle_of_attack_deg=0.0,# Freestream incidence (the Pazy rig turns about its vertical axis).
        sideslip_deg=0.0,# Must be zero with wing.symmetric = true.
        azimuth_step_deg=5.0,# Rotor angle per time step.
        end_time_s=0.1,# Duration after initialization.
        interaction_on=true,# Wing–propeller aerodynamic influence.
        near_field_force_model=:imperial # The nonlinear interface requires :imperial.
    )

    # 6. Aerodynamic finite core
    aerodynamic = (
        core_radius_m=nothing,# nothing: 0.014 * blade chord (the Chang ratio), for every surface.
    )

    # 7. Retained wake length (one row is shed per time step)
    wake = (
        # Wing wake length in wing chords: 58 rows at 5 deg, 8,000 rpm and 40 m/s. The cut
        # wake lowers the steady wing lift by 7.4 % (10 chords: 0.8 %;
        # validation/check_wing_wake_length.jl): use 10 chords to confirm a flutter boundary.
        wing_chords=2.43,
        retained_revolutions_propeller=1.0,# rows = ceil(revolutions*360/azimuth step).
        maximum_rows_wing=nothing,# A number replaces wing_chords.
        maximum_rows_propeller=nothing # A number replaces retained_revolutions_propeller.
    )

    # 8. Pitch-moment pulse on the nacelle and initial mount state
    # The default pulse scales with the mount, so that every mount frequency gets the
    # same peak rotation (about 0.3 deg): a sin^2 pulse of a sixth of the mount period
    # whose peak moment K*theta turns the spring by impulse_static_rotation_deg.
    excitation = (
        impulse_start_s=0.005,
        impulse_duration_s=nothing,# sin^2 pulse; nothing: a sixth of the mount period.
        impulse_magnitude_nm=nothing,# Peak pitch moment; nothing: K*impulse_static_rotation_deg.
        impulse_static_rotation_deg=0.6,# Static mount rotation under the peak moment.
        impulse_rotor=1,# Propeller index receiving the pulse.
        initial_eta=nothing,# :rigid_pylon only: [pitch,yaw] per rotor in rad; nothing = zeros.
        initial_eta_velocity=nothing
    )

    # 9. Time integration and strong fluid–structure coupling
    solver = (
        support=support,
        time_step_s=nothing,# nothing: time for one azimuth step.
        maximum_newton_iterations=25,# Augmented beam/rotor Newton per coupling iteration.
        newton_tolerance=1e-8,# Scaled mechanical residual.
        maximum_coupling_iterations=30,
        coupling_relaxation=0.6,# Under-relaxation of the aerodynamic loads, in (0,1].
        surface_velocity=:finite_difference,# or :analytic (nodal and rotor rates).
        geometry_tolerance=1e-7,
        velocity_tolerance=1e-6,
        load_tolerance=1e-5,
        coupled_equilibrium_tolerance=1e-6,
        maximum_relative_angle=0.35,# Stop limit for the rigid-pylon pitch/yaw angles (rad).
        progress_frequency=100 # Print every N steps.
    )

    # 10. Mean-equilibrium initialization (wing loaded by the time-averaged UVLM loads)
    initialization = (
        mode=initialization_mode,
        maximum_iterations=15,
        relaxation=0.6,
        tolerance=1e-5,
        minimum_revolutions=4,# Rotor revolutions per fixed-shape aerodynamic settling.
        maximum_revolutions=20,
        periodic_load_tolerance=1e-3
    )

    # 11. Beam pylon (support = :beam_pylon only). The pylon runs from the wing node
    # to the hub; the nacelle body (mass, inertia, spin) sits on the pylon node at
    # its centre of mass. The mount damping ratio becomes Kelvin–Voigt damping.
    pylon = (
        elements=4,
        # nothing: EI that gives the nacelle its mounting frequency on the rigid wing.
        EI_pitch=nothing,
        EI_yaw=nothing,
        EA=1e7,
        GA=1e7,
        GJ=1e3,
        # Distributed pylon mass, taken from the nacelle body: the totals stay the nacelle's.
        mass_per_length_kgpm=0.0,
        rotary_inertia_per_length=0.0
    )

    # 12. Files and plots
    output = (
        directory=normpath(joinpath(@__DIR__,"..","output")),
        label="pazy_propeller_" * String(support),
        write_results=true,
        plot_results=true,
        save_structural_history=false
    )

    return (; model,wing,scaling,propeller,nacelle,simulation,aerodynamic,wake,excitation,
        solver,initialization,pylon,output)
end
