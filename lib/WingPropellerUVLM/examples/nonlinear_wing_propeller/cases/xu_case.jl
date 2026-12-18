# Xu wing–propeller case on the nonlinear AeroBeams wing (beam + UVLM): reference settings.
# The main parameters can be changed in run_case.jl (caseName = :xu) without editing this file.
# Lengths are in metres, time in seconds, angles in degrees, masses in kg, moments in N m.
#
# Groups 1 to 6 use the groups and keys of wing_propeller_aeroelastic/cases/xu_case.jl,
# the linear model of the same case: nothing keeps the value of that file. The wing,
# rotor, mount and speed law (constant advance ratio) are therefore the same in both
# models, which validation/compare_linear_model.jl uses to check this implementation.
# FORMULATION.md, Section 14.

# Return a fresh set of editable defaults for the nonlinear Xu case.
# support: :rigid_pylon only (rigid nacelle on pitch/yaw springs at a pivot)
# initialization_mode: :mean_equilibrium (loaded wing) or :unloaded
function xu_case_defaults(; support=:rigid_pylon,initialization_mode=:mean_equilibrium)
    support == :rigid_pylon || throw(ArgumentError("the xu case has support = :rigid_pylon only"))
    model = :xu

    # 1. Wing (xu_case.jl group 1): tapered, straight elastic axis at mid-chord
    wing = (
        structural_elements=nothing,# 20; the attachment station is a node.
        spanwise_panels=nothing,# UVLM panels; nothing: 20.
        chordwise_panels=nothing,# 5.
        symmetric=nothing,# false; wing image across the root (the rotor is not mirrored).
        mass_per_length_kgpm=nothing,
        EI_out_of_plane_nm2=nothing,
        GJ_nm2=nothing,
        # In-plane bending and axial stiffness = multiplier * EI, as the linear beam.
        inactive_stiffness_multiplier=nothing
    )

    # 2. Propeller (xu_case.jl group 2)
    propeller = (
        radial_panels=nothing,# 5.
        chordwise_panels=nothing,# 5.
        attachment_eta=nothing,# 1.6/5.7: node 5 at y = 1.6 m.
        advance_ratio=nothing,# 1.96, held: Omega = pi*V/(J*R).
        beta75_deg=nothing # 35.
    )

    # 3. Nacelle and mount (xu_case.jl group 3): rigid body on pitch/yaw springs
    structural = (
        mass_kg=nothing,
        spin_inertia_kgm2=nothing,
        pitch_yaw_inertia_kgm2=nothing,# About the pivot.
        pitch_yaw_first_moment_kgm=nothing,# About the pivot; negative upstream.
        mounting_frequency_hz=nothing,# 7 Hz: K = I*(2*pi*f)^2.
        damping_ratio=nothing,
        pivot_from_ea_m=nothing,
        hub_from_pivot_m=nothing
    )

    # 4. Flow and time grid
    simulation = (
        freestream_speed_mps=nothing,# 77.
        air_density_kgpm3=nothing,
        angle_of_attack_deg=nothing,
        azimuth_step_deg=nothing,# 5; dt = 5.39e-4 s at 77 m/s.
        end_time_s=0.5,# Duration after initialization.
        interaction_on=nothing,
        near_field_force_model=:imperial # The nonlinear interface requires :imperial.
    )

    # 5. Aerodynamic finite core: one fixed radius for every surface.
    aerodynamic = (
        core_radius_m=nothing,# nothing: chord_core_factor * blade chord (1.88 mm).
        chord_core_factor=nothing # 0.02.
    )

    # 6. Retained wake length (one row is shed per time step)
    wake = (
        wing_chords=nothing,# 2.9 mean chords (72 rows).
        propeller_revolutions=nothing # 1.
    )

    # 7. Nonlinear beam: Euler–Bernoulli limit of the AeroBeams sections
    beam = (
        shear_stiffness=1e12,
        bending_rotary_inertia_fraction=1e-4 # Rotary inertia of the bending slope / I_alpha.
    )

    # 8. Pitch-moment pulse on the nacelle and initial mount state
    excitation = (
        impulse_start_s=0.02,
        impulse_duration_s=0.03,# sin^2 pulse, about a fifth of the mount period.
        impulse_magnitude_nm=500.0,# Peak pitch moment (0.4 deg static mount rotation).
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
        label="xu_aerobeams",
        write_results=true,
        plot_results=true,
        save_structural_history=false
    )

    return (; model,wing,propeller,structural,simulation,aerodynamic,wake,beam,excitation,
        solver,initialization,output)
end
