# Nonlinear Chang wing–propeller case (AeroBeams beam + UVLM): reference settings.
# The main parameters can be changed in run_case.jl (caseName = :chang) without editing this file.
# Lengths are in metres, time in seconds, angles in degrees, and moments in N m.
# nothing selects an automatic value where explained below.
# This file is independent of chang_linear_aeroelastic/chang_case.jl.
# Validation scripts start from these defaults and override only mesh sizes and durations.

# Return a fresh set of editable defaults for one nonlinear Chang case.
# support:
#   :reduced     Chang assumed-mode flexible pylon (2 coordinates per rotor)
#   :rigid_pylon rigid pylon/nacelle on pitch/yaw springs at a pivot (Bohnisch mount)
#   :beam_pylon  pylon modelled as an AeroBeams beam with the rotor at its tip
# initialization_mode: :mean_equilibrium (loaded wing) or :unloaded
function chang_case_defaults(; support=:reduced,initialization_mode=:mean_equilibrium)
    model = :chang# Wing model of this case file (pazy_case.jl: :pazy).
    initializationMode = initialization_mode
    freestreamSpeed = 80.0
    azimuthStep = 5.0

    # 1. Wing geometry and mesh
    wing = (
        root_chord_m=1.8,
        tip_chord_m=1.8,
        span_m=7.5,# Modelled span, from the clamped root to the tip.
        symmetric=false,# Wing image across y=0; false for an asymmetric installation.
        spanwise_panels=20,# Also sets the number of structural wing elements.
        chordwise_panels=10
    )

    # 2. Propeller geometry, mesh, and installation
    propeller = (
        radius_m=1.15,
        chord_m=0.197,# Constant blade chord.
        blades=4,
        radial_panels=10,
        chordwise_panels=10,
        # RPM specified at trim_speed_mps. solver.speed_policy decides whether
        # the RPM or the advance ratio is held when the airspeed changes.
        rotation_rpm=1232.63301527,
        trim_speed_mps=65.0,
        # One entry per propeller: 0 = wing root, 1 = wing tip. The nearest
        # structural node is used; check parameters.prop_attach_nodes.
        attachment_eta=[0.83],
        collective_pitch_offset_deg=0.0 # Added to the Chang blade-angle distribution.
    )

    # 3. Flow and time grid
    simulation = (
        air_density_kgpm3=1.225,
        freestream_speed_mps=freestreamSpeed,
        angle_of_attack_deg=3.0,
        sideslip_deg=0.0,
        azimuth_step_deg=azimuthStep,# Rotor angle advanced per time step.
        end_time_s=0.25,# Duration after initialization.
        # true: wing–propeller aerodynamic influence. Blades of one rotor always interact.
        interaction_on=true,
        near_field_force_model=:imperial # The nonlinear interface requires :imperial.
    )

    # 4. Aerodynamic finite core and load geometry
    aerodynamic = (
        core_radius_m=0.014 * 0.197,# Fixed radius for wing, blades and wakes.
        elastic_axis_fraction=0.30,# Chord fraction measured from the leading edge.
        # Pivot of the Chang assumed-mode pitch/yaw rotation, as a fraction of the
        # pylon length from the hub (:reduced support only). The rotor disk and its
        # blade mesh stay at the physical hub, one full pylon length from the wing
        # elastic axis. 0.5 is exact for the mode phi(s) = s^2/(2L) (FORMULATION.md §3.4).
        hub_load_arm_factor=0.5
    )

    # 5. Retained wake length
    wake = (
        # One row is shed per time step.
        wing_chords=2.43,# Wing wake length in mean wing chords (100 rows at 5 deg).
        retained_revolutions_propeller=1.0 # rows = ceil(revolutions*360/azimuth step).
    )

    # 6. Chang pylon/rotor data (used by both supports; the beam pylon calibrates EI from these)
    structural = (
        propeller_damping_ratio=0.0,# Must be zero for :beam_pylon.
        stiffness_damping_ratio=0.0,# Must be zero: not a nonlinear material law.
        damping_reference_frequency_hz=nothing,# nothing: pitch frequency.
        pitch_frequency_hz=7.97,
        yaw_frequency_hz=7.97,
        pitch_stiffness_nm_per_rad=19220.0,
        yaw_stiffness_nm_per_rad=18916.0,
        twist_frequency_hz=12.73,# Frequency/stiffness pair defines the spin inertia.
        twist_stiffness_nm_per_rad=16835.0,
        pylon_length_m=5.6 * 0.3048,# Original Chang value: 5.6 ft.
        pylon_mass_per_length_kgpm=0.0506 * 14.5939029372064 / 0.3048,# 0.0506 slug/ft.
        blade_mass_kg=1.44
    )

    # 7. Pitch-moment pulse and initial support state
    excitation = (
        impulse_start_s=0.15,
        impulse_duration_s=0.02,# sin^2 pulse duration.
        impulse_magnitude_nm=200.0,# Peak pitch moment; 0 gives the unperturbed response.
        impulse_rotor=1,# Propeller index receiving the pulse.
        initial_eta=nothing,# :reduced only: [pitch,yaw] per rotor in rad; nothing = zeros.
        initial_eta_velocity=nothing
    )

    # 8. Time integration and strong fluid–structure coupling
    solver = (
        support=support,
        time_step_s=nothing,# nothing: time for one azimuth step.
        speed_policy=:fixed_advance_ratio,# :fixed_rpm or :fixed_advance_ratio.
        maximum_newton_iterations=25,# Augmented beam/rotor Newton per coupling iteration.
        newton_tolerance=1e-8,# Scaled mechanical residual.
        maximum_coupling_iterations=30,
        coupling_relaxation=0.6,# Under-relaxation of the aerodynamic loads, in (0,1].
        surface_velocity=:finite_difference,# UVLM surface velocity: :finite_difference (grid difference) or :analytic (nodal and rotor rates).
        geometry_tolerance=1e-7,
        velocity_tolerance=1e-6,
        load_tolerance=1e-5,
        coupled_equilibrium_tolerance=1e-6,
        maximum_relative_angle=0.35,# Stop limit for the reduced pitch/yaw angles (rad).
        progress_frequency=100 # Print every N steps.
    )

    # 9. Mean-equilibrium initialization (wing loaded by the time-averaged UVLM loads)
    initialization = (
        mode=initializationMode,
        maximum_iterations=15,
        relaxation=0.6,
        tolerance=1e-5,
        minimum_revolutions=4,# Rotor revolutions per fixed-shape aerodynamic settling.
        maximum_revolutions=20,
        periodic_load_tolerance=1e-3
    )

    # 10. Beam pylon (support = :beam_pylon only); nothing selects the Chang-calibrated value
    pylon = (
        elements=4,
        EI_pitch=nothing,# nothing: pitch_stiffness_nm_per_rad * pylon_length_m.
        EI_yaw=nothing,
        EA=1e10,
        GA=1e10,
        GJ=1e8,
        rotary_inertia_per_length=1e-3,
        rotor_transverse_inertia=nothing,
        rotor_inertia_tensor=nothing,
        rotor_mass=nothing,
        spin_inertia=nothing
    )

    # 11. Rigid pylon on a spring hinge (support = :rigid_pylon only; Bohnisch formulation).
    # Lengths are along the chord, + downstream; nothing selects the Chang-derived value.
    rigid_pylon = (
        pivot_from_ea_m=0.0,# Hinge position from the wing elastic axis (Bohnisch: -0.2).
        hub_from_pivot_m=nothing,# nothing: hub one pylon length upstream of the elastic axis.
        # Rigid-body data about the pivot. nothing: Chang uniform pylon + rotor point mass.
        mass_kg=nothing,# If set, also give first_moment_kgm and transverse_inertia_kgm2.
        first_moment_kgm=nothing,# sum(m*x) about the pivot (negative upstream).
        transverse_inertia_kgm2=nothing,# Pitch/yaw inertia about the pivot.
        # nothing: K = I_pivot*(2*pi*f)^2 with structural.pitch/yaw_frequency_hz.
        pitch_stiffness_nm_per_rad=nothing,
        yaw_stiffness_nm_per_rad=nothing,
        damping_ratio=0.0
    )

    # 12. Files and plots
    output = (
        directory=normpath(joinpath(@__DIR__,"..","output")),
        label="chang_aerobeams" * (support == :reduced ? "" : "_" * String(support)),
        write_results=true,
        plot_results=true,
        save_structural_history=false
    )

    return (; model,wing,propeller,simulation,aerodynamic,wake,structural,excitation,solver,
        initialization,pylon,rigid_pylon,output)
end
