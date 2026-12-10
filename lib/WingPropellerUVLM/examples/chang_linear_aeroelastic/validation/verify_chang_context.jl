# Configuration isolation and interleaved aerodynamic trials in one Julia session.
# Run with --project=lib/WingPropellerUVLM from the repository root.
using Test
using LinearAlgebra
using WingPropellerUVLM: snapshot_uvlm,legacy_imperial_segment_forces!

include(joinpath(@__DIR__,"..","src","ChangAeroelastic.jl"))
using .ChangAeroelastic
using .ChangAeroelastic: chang_aerodynamic_options,chang_excitation_options,
    chang_integration_options

BLAS.set_num_threads(1)

@testset "One resolved configuration per case" begin
    defaults = chang_case_defaults(; placement=:single)
    changes = (;
        wing=(; spanwise_panels=4,chordwise_panels=2),
        propeller=(; radial_panels=2,chordwise_panels=2),
        simulation=(; freestream_speed_mps=85.0,end_time_s=0.003,interaction_on=true),
        aerodynamic=(; segment_core_factor=0.02,chord_core_factor=0.03),
        wake=(; maximum_rows_propeller=8),
        excitation=(; trim_revolutions=0.5,trim_average_revolutions=0.25),
        integration=(; time_integrator=:generalized_alpha,newmark_alpha=0.08,rho_inf=0.8),
        coupling=(; scheme=:loose_explicit,state_tolerance=2e-6,verbose=true,maximum_iterations=12),
        output=(; plot_results=false,animate_wake=false,animation_fps=20))
    settings = override_settings(defaults; changes...)
    # Impulse start derived from the trim revolutions
    settings = merge(settings,(; excitation=merge(settings.excitation,(; impulse_start_s=nothing))))
    first_config = load_chang_configuration(settings)
    # An airspeed written as an integer is stored as a Float64
    integer_settings = override_settings(defaults; simulation=(; freestream_speed_mps=80))
    @test load_chang_configuration(integer_settings).simulation.freestream_speed_mps === 80.0
    @test first_config.simulation.freestream_speed_mps == 85.0
    # Wing wake of wing_chords mean chords; U*dt is fixed by the advance ratio and azimuth step
    rotorSpeed = 85.0 * (defaults.propeller.rotation_rpm * 2pi / 60) / defaults.propeller.trim_speed_mps
    @test first_config.wake.maximum_rows_wing ==
          ceil(Int,defaults.wake.wing_chords * 1.8 / (85.0 * deg2rad(defaults.simulation.azimuth_step_deg) / rotorSpeed))
    @test first_config.wake.maximum_rows_propeller == 8
    revolution_wake = load_chang_configuration(override_settings(defaults;
        wake=(; retained_revolutions_propeller=1.5)))
    @test revolution_wake.wake.maximum_rows_propeller ==
          ceil(Int,1.5 * 360 / defaults.simulation.azimuth_step_deg)
    @test first_config.output.animation_fps == 20
    @test first_config.structural.damping_reference_frequency_hz == defaults.structural.pitch_frequency_hz

    # Editing the settings after loading cannot change a case.
    settings.propeller.attachment_eta[1] = 0.4
    @test first_config.propeller.attachment_eta == [0.83]
    @test chang_aerodynamic_options(first_config).finite_core(2.0,0.1) == 0.06

    first_model = build_chang_model(first_config)
    first_workspace = build_chang_workspace(first_model)
    integration = chang_integration_options(first_model.config,first_model.structural,first_model.parameters)
    excitation = chang_excitation_options(first_model.config,first_model.parameters)
    @test integration.time_integrator == :generalized_alpha
    @test integration.coupling_scheme == :loose_explicit
    @test integration.coupling_verbose
    @test integration.newmark_beta.alpha == 0.08
    @test integration.generalized_alpha.rho_inf == 0.8
    @test integration.coupling.state_tolerance == 2e-6
    @test integration.coupling.maximum_iterations == 12
    @test excitation.start_time ≈ 0.5 * 2pi / abs(first_model.parameters.Ω)

    # Distinct geometry, rotor count, force model, and wake limits in the same module.
    second_settings = override_settings(chang_case_defaults(; placement=:single); changes...)
    second_settings = override_settings(second_settings;
        propeller=(; attachment_eta=[0.4,0.8]),
        simulation=(; freestream_speed_mps=70.0,interaction_on=false,
            near_field_force_model=:legacy_imperial_segments,
            propeller_moment_projection=:fixed_aero_axes,impulse_propeller_indices=[2]),
        wing=(; spanwise_panels=5,chordwise_panels=3),
        aerodynamic=(; segment_core_factor=0.02,chord_core_factor=0.04),
        wake=(; maximum_rows_wing=6,maximum_rows_propeller=7),
        excitation=(; impulse_start_s=0.1))
    second_config = load_chang_configuration(second_settings)
    second_model = build_chang_model(second_config)
    second_workspace = build_chang_workspace(second_model)
    @test second_model.near_field_force_function === legacy_imperial_segment_forces!
    @test second_config.excitation.impulse_start_s == 0.1
    @test size(first_model.structural.M) == (26,26)
    @test size(second_model.structural.M) == (34,34)
    @test first_workspace.nwake == [first_config.wake.maximum_rows_wing,8,8,8,8]
    @test second_workspace.nwake == [6,7,7,7,7,7,7,7,7]

    first_state = fill(1e-5,first_model.structural.ndof_free)
    second_state = fill(-2e-5,second_model.structural.ndof_free)
    first_snapshot = snapshot_uvlm(first_workspace.system)
    second_snapshot = snapshot_uvlm(second_workspace.system)
    before = aero_load_for_state!(first_model,first_workspace,first_snapshot,first_state,1)
    other = aero_load_for_state!(second_model,second_workspace,second_snapshot,second_state,1)
    after = aero_load_for_state!(first_model,first_workspace,first_snapshot,first_state,1)
    @test all(isfinite,before) && norm(before) > 0
    @test all(isfinite,other) && norm(other) > 0
    @test before == after
    @test first_config.propeller.attachment_eta == [0.83]

    # Reusing a model still allocates independent mutable aerodynamic storage.
    another_workspace = build_chang_workspace(first_model)
    @test another_workspace.system !== first_workspace.system
    first_workspace.iwake[1] = 1
    @test another_workspace.iwake[1] == 0
    first_config.propeller.attachment_eta[1] = 0.2
    @test first_model.config.propeller.attachment_eta == [0.83]


    @test_throws MethodError load_chang_configuration(override_settings(defaults;
        integration=(; rho_inf="bad")))
    @test_throws MethodError load_chang_configuration(override_settings(defaults;
        simulation=(; interaction_on="maybe")))
    @test_throws ErrorException load_chang_configuration(override_settings(defaults;
        simulation=(; freestream_speed_mps=0)))
    default_config = load_chang_configuration()
    @test default_config.integration.time_integrator == :newmark_beta
    @test default_config.coupling.scheme == defaults.coupling.scheme
    @test_throws ErrorException load_chang_configuration(override_settings(defaults;
        integration=(; time_integrator=:unknown)))
    @test_throws ErrorException load_chang_configuration(override_settings(defaults;
        coupling=(; scheme=:unknown)))
end
