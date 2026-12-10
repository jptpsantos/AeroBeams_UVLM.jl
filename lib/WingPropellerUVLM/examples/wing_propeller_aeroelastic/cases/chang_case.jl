# Chang wing–propeller case: edit the run settings in this file.
# The values are those of chang_linear_aeroelastic/chang_case.jl. The tabulated
# Chang wing mass/stiffness and blade distributions are reference data in
# chang_linear_aeroelastic/src/chang_model_parameters.jl.
# Lengths in metres, time in seconds, angles in degrees.

const CHANG_EXAMPLE_DIRECTORY = normpath(joinpath(@__DIR__,"..","..","chang_linear_aeroelastic"))

if !isdefined(@__MODULE__,:ChangAeroelastic)
    include(joinpath(CHANG_EXAMPLE_DIRECTORY,"src","ChangAeroelastic.jl"))
end

# Return a fresh set of editable settings for one Chang case.
function chang_case_defaults()
    # Select one placement. B is the outboard station at 83% semispan.
    placement = :BD  # :single, :BF, :BE, or :BD

    attachmentEta = (
        single=[0.83],
        BF=[0.18,0.83],
        BE=[0.28,0.83],
        BD=[0.42,0.83]
    )[placement]
    twin = length(attachmentEta) == 2

    # 1. Wing geometry and mesh
    wing = (;
        root_chord_m=1.8,
        tip_chord_m=1.8,
        span_m=7.5,# Modelled span, from the clamped root to the tip.
        symmetric=false,# Wing + wing-wake images across y=0 (X-Z plane).
        spanwise_panels=twin ? 30 : 20,# Also sets the number of structural beam elements.
        chordwise_panels=10
    )

    # 2. Propeller geometry, mesh, installation and speed
    propeller = (;
        radius_m=1.15,
        chord_m=0.197,# Constant blade chord.
        blades=4,
        radial_panels=10,# Panels along each blade.
        chordwise_panels=10,# Panels across each blade chord.
        # Rotor speed: constant advance ratio. The trim RPM of the operating
        # condition is given at trim_speed_mps and scales with airspeed.
        operating_condition=:windmilling,# or :thrusting (twin placements)
        trim_rpm=(
            single=(windmilling=1232.63301527,),
            twin=(windmilling=1232.63301527,thrusting=1333.10988393)
        ),
        trim_speed_mps=65.0,
        # One entry per propeller: 0 = wing root, 1 = wing tip.
        attachment_eta=attachmentEta,
        collective_pitch_offset_deg=0.0 # Added to the Chang blade-angle distribution.
    )

    # 3. Flow condition and simulation time
    simulation = (;
        air_density_kgpm3=1.225,
        freestream_speed_mps=82.0,
        angle_of_attack_deg=3.0,
        sideslip_deg=0.0,
        azimuth_step_deg=5.0,# Rotor angle advanced per time step.
        end_time_s=5.0,
        # true: include wing–propeller and propeller–propeller aerodynamic influence.
        # false: isolate those groups; blades within each propeller still interact.
        interaction_on=false
    )

    # 4. Aerodynamic finite core and load geometry
    aerodynamic = (;
        # A number selects a fixed radius in metres. nothing uses
        # max(segment_core_factor * segment length, chord_core_factor * chord).
        core_radius_m=1e-6,
        segment_core_factor=1e-2,
        chord_core_factor=3e-2,
        elastic_axis_fraction=0.30 # Chord fraction measured from the leading edge.
    )

    # 5. Retained wake length (one row is shed per time step)
    wake = (;
        wing_chords=twin ? 1.75 : 1.2,# Wake length in mean wing chords (72 or 50 rows at 82 m/s).
        propeller_revolutions=1.0 # Wake length in rotor revolutions. Use 3.0 for the paper's wake cutoff.
    )

    # 6. Structural time integration
    integration = (;
        time_integrator=:newmark_beta,# or :generalized_alpha
        newmark_alpha=0.05,
        generalized_alpha_rho_infinity=0.9
    )

    # 7. Partitioned aeroelastic coupling
    coupling = (;
        scheme=:implicit_predictor_corrector,# or :loose_explicit
        maximum_iterations=10,
        state_tolerance=1.0e-5,# Scaled change in displacement.
        load_tolerance=1.0e-2,# Scaled change in aerodynamic load.
        equilibrium_tolerance=1.0e-10,# Structural linear-solve residual.
        coupled_equilibrium_tolerance=1.0e-4,# Equilibrium with the updated aero load.
        relaxation=1.0 # 1 = full update; smaller values under-relax.
    )

    # 8. Structural damping and pylon/rotor properties
    structural = (;
        propeller_damping_ratio=0.0,
        stiffness_damping_ratio=0.0,# Global stiffness-proportional Rayleigh damping.
        damping_reference_frequency_hz=nothing,# nothing: use the pitch frequency below.
        pitch_frequency_hz=7.97,
        yaw_frequency_hz=7.97,
        pitch_stiffness_nm_per_rad=19220.0,
        yaw_stiffness_nm_per_rad=18916.0,
        twist_frequency_hz=12.73,# Frequency/stiffness pair defines rotor axial inertia.
        twist_stiffness_nm_per_rad=16835.0,
        pylon_length_m=5.6 * 0.3048,# Original Chang value: 5.6 ft.
        pylon_mass_per_length_kgpm=0.0506 * 14.5939029372064 / 0.3048,# 0.0506 slug/ft.
        blade_mass_kg=1.44
    )

    return (; wing,propeller,simulation,aerodynamic,wake,integration,coupling,structural)
end

"""
    create_Chang(parameters=chang_case_defaults(); keywords...)

Build the Chang case from its settings, with the Chang linear model tables. The
keywords override the mesh, attachment, operating-condition and advance-ratio
settings of `parameters`.
"""
function create_Chang(parameters=chang_case_defaults();
    element_count::Integer=parameters.wing.spanwise_panels,
    wing_spanwise_panels::Integer=element_count,
    wing_chordwise_panels::Integer=parameters.wing.chordwise_panels,
    propeller_radial_panels::Integer=parameters.propeller.radial_panels,
    propeller_chordwise_panels::Integer=parameters.propeller.chordwise_panels,
    propeller_attachment_eta=parameters.propeller.attachment_eta,
    operating_condition::Symbol=parameters.propeller.operating_condition,
    propeller_advance_ratio=nothing # nothing: from the trim RPM at trim_speed_mps
)
    element_count > 0 && wing_spanwise_panels > 0 && wing_chordwise_panels > 0 ||
        throw(ArgumentError("wing element and panel counts must be positive"))
    propeller_radial_panels > 0 && propeller_chordwise_panels > 0 ||
        throw(ArgumentError("propeller panel counts must be positive"))
    attachment_eta =
        propeller_attachment_eta isa Real ?
        [Float64(propeller_attachment_eta)] : collect(Float64,propeller_attachment_eta)
    all(eta -> isfinite(eta) && 0 <= eta <= 1,attachment_eta) ||
        throw(ArgumentError("every propeller attachment eta must lie in [0, 1]"))
    trimRpm = length(attachment_eta) == 2 ? parameters.propeller.trim_rpm.twin :
              parameters.propeller.trim_rpm.single
    haskey(trimRpm,operating_condition) || throw(ArgumentError(
        "No Chang trim RPM for $operating_condition with $(length(attachment_eta)) propeller(s)"))
    # Propeller settings in the Chang linear format
    propellerSettings = merge(Base.structdiff(parameters.propeller,(; operating_condition=0,trim_rpm=0)),
        (; rotation_rpm=trimRpm[operating_condition]))

    # Chang linear configuration with these settings. Its remaining entries
    # (excitation, output, force model) are not used by this case.
    linear = ChangAeroelastic.chang_case_defaults()
    config = ChangAeroelastic.load_chang_configuration(merge(linear,(;
        wing=merge(linear.wing,parameters.wing,(;
            spanwise_panels=Int(element_count),
            chordwise_panels=Int(wing_chordwise_panels))),
        propeller=merge(linear.propeller,propellerSettings,(;
            radial_panels=Int(propeller_radial_panels),
            chordwise_panels=Int(propeller_chordwise_panels),
            attachment_eta)),
        # The pitch impulse is not used here; the index only has to name a propeller.
        simulation=merge(linear.simulation,parameters.simulation,
            (; impulse_propeller_indices=[length(attachment_eta)])),
        aerodynamic=merge(linear.aerodynamic,parameters.aerodynamic),
        structural=parameters.structural)); env=Dict{String,String}())
    chang = ChangAeroelastic.build_chang_model_parameters(config)

    # Structural wing and propellers (assumed-mode pylon) as in chang_linear_aeroelastic;
    # here the wing gains its aerodynamic geometry and the rotors a constant advance ratio.
    structural = ChangAeroelastic.chang_structural_case(chang)
    wing = merge(structural.wing,(;
        geometry=(;
            root_chord=config.wing.root_chord_m,
            tip_chord=config.wing.tip_chord_m,
            xle_root=chang.xle[1],
            xle_tip=chang.xle[2],
            elastic_axis_fraction=config.aerodynamic.elastic_axis_fraction
        )
    ))
    trimAngularSpeed = config.propeller.rotation_rpm * 2pi / 60
    advance_ratio = something(propeller_advance_ratio,
        pi * config.propeller.trim_speed_mps / (trimAngularSpeed * chang.R_prop))
    isfinite(advance_ratio) && advance_ratio != 0 ||
        throw(ArgumentError("propeller_advance_ratio must be finite and nonzero"))
    propellers = [
        merge(propeller,(;
            blades=chang.Nb_prop,
            blade_chord=chang.c_prop,
            radial_panels=chang.ns_prop,
            chordwise_panels=chang.nc_prop,
            blade_twists=copy(chang.blade_twists_prop),
            speed_model=:constant_advance_ratio,
            advance_ratio
        ))
        for propeller in structural.propellers
    ]
    operating_condition = (;
        freestream_speed=chang.Vinf,
        air_density=chang.ref.rho,
        angle_of_attack=chang.alpha,
        sideslip=config.simulation.sideslip_deg * pi / 180
    )
    aerodynamic = (;
        spanwise_panels=wing_spanwise_panels,
        chordwise_panels=wing_chordwise_panels,
        mirror=chang.mirror_wing,
        symmetric=chang.symmetric_wing
    )
    return (; wing,propellers,operating_condition,aerodynamic,
        solver_options=solver_options_from(parameters),
        legacy_config=config,legacy_parameters=chang)
end
