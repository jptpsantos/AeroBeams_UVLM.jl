# Xu wing–propeller case: edit the run settings in this file.
# Reference: V. Q. Liu Xu, *Propeller-Wing Whirl Flutter* (TU Delft, 2020),
# Tables 9.1, 9.3 and 9.4. Lengths in metres, time in seconds, angles in degrees.

# Return a fresh set of editable settings for one Xu case.
function xu_case_defaults()
    # 1. Wing geometry, structure and mesh (Table 9.1)
    wing = (;
        semispan_m=11.4 / 2,
        root_chord_m=1.25,
        tip_chord_m=0.8,
        elastic_axis_fraction=0.5,# Chord fraction from the leading edge.
        mass_per_length_kgpm=25.0,
        gyration_radius_chord_fraction=0.25,# Torsional inertia = m * (0.25 c)^2.
        EI_out_of_plane_nm2=7.0e5,
        GJ_nm2=2.0e5,
        # In-plane bending and axial stiffness = multiplier * EI (suppressed DOFs).
        inactive_stiffness_multiplier=1.0e4,
        structural_elements=20,
        spanwise_panels=20,
        chordwise_panels=5,
        symmetric=false # Wing + wing-wake images across y=0 (X-Z plane); propellers are not mirrored.
    )

    # 2. Propeller geometry, mesh, installation and speed (Tables 9.3 and 9.4)
    propeller = (;
        radius_m=1.524 / 2,
        root_radius_m=0.125,
        blades=3,
        blade_chord_m=0.094,
        radial_panels=5,
        chordwise_panels=5,
        # Root=0 and tip=1. Attachment node = round(eta*structural_elements)+1.
        attachment_eta=1.6 / (11.4 / 2),
        # Rotor speed: constant advance ratio J = pi*V/(Omega*R) (windmilling law).
        advance_ratio=1.96,
        beta75_deg=35.0,# Blade angle at 0.75R.
        flat_pitch=false # true: the same blade angle at every radius.
    )

    # 3. Nacelle structural properties (Table 9.4)
    structural = (;
        mass_kg=43.0,
        spin_inertia_kgm2=1.55,
        pitch_yaw_inertia_kgm2=36.65,
        pitch_yaw_first_moment_kgm=-39.38,
        mounting_frequency_hz=7.0,# Pitch and yaw stiffness = I * (2 pi f)^2.
        damping_ratio=0.005,
        # Pitch = yaw axis on the elastic axis (mid-chord, l_θ = l_ψ = 0); rotor hub
        # e_θ = e_ψ = 1.16 m ahead of it (negative: upstream). Table 9.4.
        pivot_from_ea_m=0.0,
        hub_from_pivot_m=-1.16
    )

    # 4. Flow condition and simulation time
    simulation = (;
        freestream_speed_mps=77.0,
        air_density_kgpm3=0.962870,
        angle_of_attack_deg=0.0,
        sideslip_deg=0.0,
        azimuth_step_deg=5.0,# Rotor angle advanced per time step.
        end_time_s=0.001,# Short smoke run; increase for response studies.
        interaction_on=true,# Wing–propeller aerodynamic interaction.
        # :total: full aerodynamic load on the undeformed wing from t = 0.
        # :perturbation: as chang_linear_aeroelastic, the structure is held until
        # impulse_start_s, then carries the aerodynamic load minus its mean over the
        # trim_average_revolutions before impulse_start_s (plus the impulse).
        # :trimmed_total: the structure is moved to its static deflection under the mean
        # full load (static_deflection_updates updates), then released at
        # impulse_start_s under the full aerodynamic load (plus the impulse).
        structural_load=:total
    )

    # 5. Aerodynamic finite core
    aerodynamic = (;
        # A number selects a fixed radius in metres. nothing uses
        # max(segment_core_factor * segment length, chord_core_factor * chord).
        core_radius_m=nothing,
        segment_core_factor=0.05,
        chord_core_factor=0.02
    )

    # 6. Retained wake length (one row is shed per time step)
    wake = (;
        wing_chords=2.9,# Wake length in mean wing chords (72 rows at 77 m/s).
        propeller_revolutions=1.0 # Wake length in rotor revolutions.
    )

    # 7. Structural time integration
    integration = (;
        time_integrator=:newmark_beta,# or :generalized_alpha
        newmark_alpha=0.05,
        generalized_alpha_rho_infinity=1.0
    )

    # 8. Partitioned aeroelastic coupling
    coupling = (;
        scheme=:loose_explicit,# or :implicit_predictor_corrector
        maximum_iterations=10,
        state_tolerance=1.0e-5,
        load_tolerance=1.0e-2,
        equilibrium_tolerance=1.0e-10,
        coupled_equilibrium_tolerance=1.0e-5,
        relaxation=0.5,
        # UVLM surface velocity: :finite_difference (accepted-to-trial surface difference)
        # or :analytic (exact vertex velocities from the integrator state velocity).
        surface_velocity=:finite_difference
    )

    # 9. Pylon pitch-moment impulse (sin^2 pulse)
    excitation = (;
        impulse_propeller_indices=[1],
        impulse_magnitude_nm=0.0,# Peak pitch moment per selected propeller; 0 gives the unperturbed response.
        impulse_start_s=0.1,# :perturbation and :trimmed_total: also the end of the trim phase.
        trim_average_revolutions=1.0,# Rotor revolutions averaged into each trim load.
        static_deflection_updates=3,# :trimmed_total: static deflection updates, K q = mean load.
        deflection_ramp_revolutions=1.0,# :trimmed_total: rotor revolutions of each deflection ramp.
        impulse_duration_s=0.15
    )

    return (; wing,propeller,structural,simulation,aerodynamic,wake,integration,coupling,excitation)
end

"""
    create_Xu(parameters=xu_case_defaults(); keywords...)

Build the Xu case from its settings. The keywords override the mesh,
attachment and rotor settings of `parameters`.
"""
function create_Xu(parameters=xu_case_defaults();
    inactive_stiffness_multiplier::Real=parameters.wing.inactive_stiffness_multiplier,
    element_count::Integer=parameters.wing.structural_elements,
    wing_spanwise_panels::Integer=element_count,
    wing_chordwise_panels::Integer=parameters.wing.chordwise_panels,
    propeller_radial_panels::Integer=parameters.propeller.radial_panels,
    propeller_chordwise_panels::Integer=parameters.propeller.chordwise_panels,
    propeller_attachment_eta::Real=parameters.propeller.attachment_eta,
    propeller_advance_ratio::Real=parameters.propeller.advance_ratio,
    propeller_beta75_deg::Real=parameters.propeller.beta75_deg,
    propeller_flat_pitch::Bool=parameters.propeller.flat_pitch
)
    inactive_stiffness_multiplier >= 1 || throw(ArgumentError(
        "inactive_stiffness_multiplier must be at least one"
    ))
    element_count > 0 && wing_spanwise_panels > 0 && wing_chordwise_panels > 0 ||
        throw(ArgumentError("wing element and panel counts must be positive"))
    propeller_radial_panels > 0 && propeller_chordwise_panels > 0 ||
        throw(ArgumentError("propeller panel counts must be positive"))
    isfinite(propeller_advance_ratio) && propeller_advance_ratio != 0 ||
        throw(ArgumentError("propeller_advance_ratio must be finite and nonzero"))
    isfinite(propeller_beta75_deg) || throw(ArgumentError(
        "propeller_beta75_deg must be finite"
    ))

    # ### Wing
    semispan = parameters.wing.semispan_m
    attachment_node = attachment_node_from_span_fraction(
        element_count,
        propeller_attachment_eta
    )
    attachment_position = propeller_attachment_eta * semispan
    elementsInboard = attachment_node - 1
    elementsOutboard = element_count - elementsInboard
    # Calculate the attachment index from eta and Ne, then anchor that node at
    # the requested physical station. The remaining elements are uniform on
    # each side, retaining exact aerodynamic/structural hub colocation.
    span_nodes = if elementsInboard == 0 || elementsOutboard == 0
        collect(range(0.0,semispan; length=element_count + 1))
    else
        vcat(
            collect(range(0.0,attachment_position; length=elementsInboard + 1)),
            collect(range(
                attachment_position,
                semispan;
                length=elementsOutboard + 1
            ))[2:end]
        )
    end
    root_chord = parameters.wing.root_chord_m
    tip_chord = parameters.wing.tip_chord_m
    chordAtNodes = root_chord .+
                   (tip_chord - root_chord) .* (span_nodes ./ semispan)
    mass_per_length = parameters.wing.mass_per_length_kgpm
    EI = parameters.wing.EI_out_of_plane_nm2
    GJ = parameters.wing.GJ_nm2

    wing = (;
        span_nodes,
        stiffness=(;
            EA=inactive_stiffness_multiplier * EI / semispan^2,
            EI_in_plane=inactive_stiffness_multiplier * EI,
            EI_out_of_plane=EI,
            EI_coupling=0.0,
            GJ
        ),
        mass_model=:consistent_distributed,
        inertia=(;
            mass_per_length,
            torsional_inertia_per_length=
            mass_per_length .* (parameters.wing.gyration_radius_chord_fraction .* chordAtNodes) .^ 2,
            cg_offset_chord=0.0
        ),
        damping=(; stiffness_coefficient=0.0),
        boundary_conditions=(;
            constrained_nodes=[1],
            constrained_local_dofs=collect(1:6)
        ),
        geometry=(;
            root_chord,
            tip_chord,
            xle_root=0.0,
            xle_tip=(root_chord - tip_chord) / 2,
            elastic_axis_fraction=parameters.wing.elastic_axis_fraction
        )
    )

    # ### Propeller
    nacelle = parameters.structural
    pitchYawInertia = nacelle.pitch_yaw_inertia_kgm2
    mountingStiffness = pitchYawInertia * (2pi * nacelle.mounting_frequency_hz)^2
    firstMoment = nacelle.pitch_yaw_first_moment_kgm
    radial_panels = propeller_radial_panels
    pitch_at_75_percent_radius = deg2rad(propeller_beta75_deg)
    radius = parameters.propeller.radius_m
    root_radius = parameters.propeller.root_radius_m
    radialFraction = range(root_radius / radius,1.0; length=radial_panels + 1)
    # Xu specifies a fixed-pitch propeller and its blade angle at 0.75R. A
    # constant geometric pitch therefore gives tan(beta) * r = constant.
    # Subtract pi/2 to express the blade angles in the UVLM grid convention.
    blade_twists = propeller_flat_pitch ?
                   fill(pitch_at_75_percent_radius - pi / 2,radial_panels + 1) :
                   atan.(0.75 * tan(pitch_at_75_percent_radius) ./ radialFraction) .- pi / 2
    propellers = [(;
        attachment_node,
        radius,
        root_radius,
        blades=parameters.propeller.blades,
        blade_chord=parameters.propeller.blade_chord_m,
        radial_panels,
        chordwise_panels=propeller_chordwise_panels,
        blade_twists,
        beta75_deg=Float64(propeller_beta75_deg),
        mass=nacelle.mass_kg,
        spin_inertia=nacelle.spin_inertia_kgm2,
        pitch_inertia=pitchYawInertia,
        yaw_inertia=pitchYawInertia,
        pitch_stiffness=mountingStiffness,
        yaw_stiffness=mountingStiffness,
        damping_ratio=nacelle.damping_ratio,
        pitch_first_moment=firstMoment,
        yaw_first_moment=firstMoment,
        pitch_cross_inertia=pitchYawInertia,
        yaw_cross_inertia=pitchYawInertia,
        wing_pitch_first_moment=firstMoment,
        wing_yaw_first_moment=firstMoment,
        wing_pitch_inertia=pitchYawInertia,
        wing_yaw_inertia=pitchYawInertia,
        # Use the chapter 9 windmilling law. The table's cruise RPM is a
        # separate operating point and does not set the speed at fixed J.
        speed_model=:constant_advance_ratio,
        trim_assumption=:constant_advance_ratio,
        advance_ratio=Float64(propeller_advance_ratio)
    )]

    aerodynamic = (;
        spanwise_panels=wing_spanwise_panels,
        chordwise_panels=wing_chordwise_panels,
        mirror=false,
        symmetric=parameters.wing.symmetric,
        # Rigid nacelle: pitch/yaw rotate the rotor about the pivot, hub ahead of it
        pivot_offset=SVector(Float64(nacelle.pivot_from_ea_m),0.0,0.0),
        hub_offset=SVector(Float64(nacelle.hub_from_pivot_m),0.0,0.0)
    )
    return (; wing,propellers,operating_condition=operating_condition_from(parameters),
        aerodynamic,solver_options=solver_options_from(parameters))
end
