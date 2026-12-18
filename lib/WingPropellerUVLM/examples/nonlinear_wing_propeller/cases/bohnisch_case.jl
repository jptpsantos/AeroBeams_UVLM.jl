# Bohnisch wing–propeller case on the nonlinear AeroBeams wing (beam + UVLM): reference settings.
# The main parameters can be changed in run_case.jl (caseName = :bohnisch) without editing this file.
# Lengths are in metres, time in seconds, angles in degrees, masses in kg, moments in N m.
#
# Groups 1 to 6 use the groups and keys of wing_propeller_aeroelastic/cases/bohnisch_case.jl,
# the linear model of the same case: nothing keeps the value of that file. The wing,
# rotor, mount, fixed rpm and trimmed blade pitch are therefore the same in both
# models, which validation/compare_linear_model.jl uses to check this implementation.
# The nacelle yaw rows equal its pitch rows (axisymmetric body); Bohnisch's are zero,
# which the linear model can use because its wing does not bend in plane.
# FORMULATION.md, Section 14.

# Return a fresh set of editable defaults for the nonlinear Bohnisch case.
# support: :rigid_pylon only (rigid nacelle on pitch/yaw springs at a pivot)
# initialization_mode: :mean_equilibrium (loaded wing) or :unloaded
function bohnisch_case_defaults(; support=:rigid_pylon,initialization_mode=:mean_equilibrium)
    support == :rigid_pylon || throw(ArgumentError("the bohnisch case has support = :rigid_pylon only"))
    model = :bohnisch

    # 1. Wing (bohnisch_case.jl group 1): rectangular, elastic axis at 35 % chord
    wing = (
        structural_elements=nothing,# 20.
        spanwise_panels=nothing,# UVLM panels; nothing: 20.
        chordwise_panels=nothing,# 5.
        symmetric=nothing,# false; wing image across the root (the rotor is not mirrored).
        elastic_axis_fraction=nothing,
        center_of_mass_fraction=nothing,
        # In-plane bending and axial stiffness = multiplier * EI, as the linear beam.
        inactive_stiffness_multiplier=nothing
    )

    # 2. Propeller (bohnisch_case.jl group 2)
    propeller = (
        radial_panels=nothing,# 5.
        chordwise_panels=nothing,# 5.
        attachment_eta=nothing,# 0.5: node 11 at y = 2.85 m.
        rpm=nothing,# 2500, held.
        # :windmilling or :thrusting: beta75 from the trim table at the airspeed
        # (100-150 m/s). :fixed: the fixed beta75_deg below.
        trim_condition=nothing,
        beta75_deg=nothing
    )

    # 3. Wing and nacelle structure (bohnisch_case.jl group 8)
    structural = (
        wing_mass_per_length=nothing,
        wing_torsional_inertia_per_length=nothing,# About the elastic axis.
        wing_out_of_plane_EI=nothing,
        wing_GJ=nothing,
        wing_stiffness_damping_coefficient=nothing,# 0.001 s: Kelvin–Voigt damping of the beam.
        rotor_mass_kg=nothing,
        motor_mass_kg=nothing,
        spin_inertia_kgm2=nothing,
        transverse_inertia_kgm2=nothing,# About the pivot.
        pitch_stiffness_nm_per_rad=nothing,
        yaw_stiffness_nm_per_rad=nothing,
        propeller_damping_ratio=nothing,
        pivot_from_ea_m=nothing,# -0.2: the pivot is upstream of the elastic axis.
        rotor_cg_from_pivot_m=nothing,# Also the hub position.
        motor_cg_from_pivot_m=nothing
    )

    # 4. Flow and time grid
    simulation = (
        freestream_speed_mps=nothing,# 130.
        air_density_kgpm3=nothing,
        angle_of_attack_deg=nothing,
        azimuth_step_deg=nothing,# 5; dt = 3.33e-4 s at 2500 rpm.
        end_time_s=0.3,# Duration after initialization.
        interaction_on=nothing,
        near_field_force_model=:imperial # The nonlinear interface requires :imperial.
    )

    # 5. Aerodynamic finite core: one fixed radius for every surface.
    aerodynamic = (
        core_radius_m=nothing,# nothing: chord_core_factor * blade chord (5.4 mm).
        chord_core_factor=nothing # 0.02.
    )

    # 6. Retained wake length (one row is shed per time step)
    wake = (
        wing_chords=nothing,# 0.85 chords (25 rows).
        propeller_revolutions=nothing # 0.5.
    )

    # 7. Nonlinear beam: Euler–Bernoulli limit of the AeroBeams sections
    beam = (
        shear_stiffness=1e12,
        bending_rotary_inertia_fraction=1e-4 # Rotary inertia of the bending slope / I_alpha.
    )

    # 8. Pitch-moment pulse on the nacelle and initial mount state
    excitation = (
        impulse_start_s=0.01,
        impulse_duration_s=0.01,# sin^2 pulse, about a fifth of the mount period.
        impulse_magnitude_nm=500.0,# Peak pitch moment (0.44 deg static mount rotation).
        impulse_rotor=1,
        initial_eta=nothing,# [pitch,yaw] per rotor in rad; nothing = zeros.
        initial_eta_velocity=nothing
    )

    # 9. Time integration and strong fluid–structure coupling
    solver = (
        support=support,# :rigid_pylon, the only support of this case.
        time_step_s=nothing,# nothing: time for one azimuth step.
        maximum_newton_iterations=25,
        newton_tolerance=1e-8,
        maximum_coupling_iterations=30,
        coupling_relaxation=0.6,
        surface_velocity=:finite_difference,# or :analytic.
        geometry_tolerance=1e-7,
        velocity_tolerance=1e-6,
        load_tolerance=1e-5,
        coupled_equilibrium_tolerance=1e-6,
        maximum_relative_angle=0.35,
        progress_frequency=100
    )

    # 10. Mean-equilibrium initialization (wing loaded by the time-averaged UVLM loads)
    initialization = (
        mode=initialization_mode,
        maximum_iterations=15,
        relaxation=0.6,
        tolerance=1e-5,
        minimum_revolutions=4,
        maximum_revolutions=20,
        periodic_load_tolerance=1e-3
    )

    # 11. Files and plots
    output = (
        directory=normpath(joinpath(@__DIR__,"..","output")),
        label="bohnisch_aerobeams",
        write_results=true,
        plot_results=true,
        save_structural_history=false
    )

    return (; model,wing,propeller,structural,simulation,aerodynamic,wake,beam,excitation,
        solver,initialization,output)
end
