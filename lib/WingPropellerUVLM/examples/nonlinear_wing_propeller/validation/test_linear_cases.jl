using Test,LinearAlgebra
include(joinpath(@__DIR__,"..","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
const CA = NonlinearWingPropeller
import WingPropellerUVLM as UVLM

# Xu and Bohnisch cases of wing_propeller_aeroelastic on the nonlinear wing (FORMULATION.md §14).
# validation/compare_linear_model.jl compares the responses of the two models.

function linear_case_small(model; duration=0.002,impulse=500.0)
    c = reference_parameters(model; initialization_mode=:unloaded)
    return merge(c,(
        simulation=merge(c.simulation,(end_time_s=duration,)),
        excitation=merge(c.excitation,(impulse_magnitude_nm=impulse,impulse_start_s=0.0,
            impulse_duration_s=duration)),
        solver=merge(c.solver,(progress_frequency=1000,)),
        output=merge(c.output,(write_results=false,plot_results=false))))
end

"""Lowest `count` frequencies (Hz) of an AeroBeams model."""
function aerobeams_frequencies(model,count)
    eigen = CA.AB.create_EigenProblem(model=deepcopy(model),systemSolver=CA.AB.create_LinearSolver(),
        eigenmethod=:fulldecomp)
    CA.AB.solve!(eigen)
    return sort(imag.(filter(λ -> imag(λ) > 2pi * 0.01,eigen.eigensolution.λ)))[1:count] ./ (2pi)
end

@testset "Xu and Bohnisch references from the linear case files" begin
    xu = build_linear_case_reference(reference_parameters(:xu))
    p,rotor = xu.parameters,only(xu.case.propellers)
    @test p.prop_attach_nodes == [7] && p.propeller_span_positions[1] ≈ 1.6
    @test p.Ω ≈ pi * 77.0 / (1.96 * 0.762)
    @test p.dt[1] * p.Ω ≈ deg2rad(5.0)
    @test p.blade_twists_prop == rotor.blade_twists && p.root_radius_prop == 0.125
    @test p.L_pylon ≈ 1.16
    @test xu.aerodynamic_options.core_radius_m ≈ 0.02 * 0.094
    @test xu.settings.aerodynamic.core_radius_m == xu.aerodynamic_options.core_radius_m
    @test (xu.aerodynamic_options.maximum_wake_rows_wing,xu.aerodynamic_options.maximum_wake_rows_propeller) == (72,72)
    # The tapered wing keeps a straight elastic axis at mid-chord.
    @test all(p.xle_distribution .+ 0.5 .* p.chord .≈ 0.625)

    bohnisch = build_linear_case_reference(reference_parameters(:bohnisch))
    p,rotor = bohnisch.parameters,only(bohnisch.case.propellers)
    @test p.prop_attach_nodes == [11] && p.Ω ≈ 2500 * 2pi / 60
    @test p.beta75_deg == rotor.beta75_deg # Windmilling trim at 130 m/s.
    @test p.L_pylon ≈ 0.6 && p.root_radius_prop == 0.0

    # Values of the configuration reach the linear case; :fixed runs at beta75_deg.
    config = reference_parameters(:bohnisch)
    fixed = merge(config,(propeller=merge(config.propeller,(trim_condition=:fixed,beta75_deg=30.0)),
        structural=merge(config.structural,(motor_mass_kg=30.0,)),))
    r = build_linear_case_reference(fixed)
    @test r.parameters.beta75_deg == 30.0 && only(r.case.propellers).mass ≈ 38.8
    @test !haskey(r.case,:trim)
    @test_throws ArgumentError create_NonlinearWingPropellerProblem(merge(config,
        (solver=merge(config.solver,(support=:beam_pylon,)),)))
end

@testset "Wing sections and mount of the linear cases" begin
    for model in (:xu,:bohnisch)
        reference = build_linear_case_reference(reference_parameters(model))
        w = reference.case.wing
        sections = linear_case_wing_sections(reference)
        S,M = first(sections.stiffness),first(sections.inertia)
        @test S[5,5] == w.stiffness.EI_out_of_plane && S[4,4] == w.stiffness.GJ
        @test S[6,6] == w.stiffness.EI_in_plane && S[1,1] == w.stiffness.EA
        @test M[1,1] == w.inertia.mass_per_length
        # Centre of mass aft of the elastic axis: inertia coupling of heave and twist.
        @test M[3,4] ≈ w.inertia.mass_per_length * w.inertia.cg_offset_chord
        wing = build_wing(reference)
        @test wing.metadata.mass_kg ≈ w.inertia.mass_per_length * last(w.span_nodes)
        # Dry wing frequencies: AeroBeams beam against the linear Euler–Bernoulli beam.
        linear = UVLM.structural_natural_frequencies(
            UVLM.assemble_wing_propeller_structure(w,[],reference.case.operating_condition); count=4)
        nonlinear = aerobeams_frequencies(wing.problem.model,4)
        println("$model dry wing frequencies [Hz]: linear ",round.(linear; sigdigits=5),
            ", AeroBeams ",round.(nonlinear; sigdigits=5))
        @test nonlinear ≈ linear rtol = 0.02
        # Rigid pylon: the linear propeller blocks about the pivot and the elastic axis.
        q = rigid_pylon_properties(reference)
        rotor = only(reference.case.propellers)
        @test (q.mass,q.first_moment,q.inertia) == (rotor.mass,rotor.pitch_first_moment,rotor.pitch_inertia)
        @test q.wing_inertia ≈ rotor.wing_pitch_inertia && q.cross_inertia ≈ rotor.pitch_cross_inertia
        component = rigid_pylon_rotor(CA.rigid_pylon_reference(reference,nothing),1,nothing)
        @test component.h ≈ rotor.spin_inertia * reference.parameters.Ω
    end
end

@testset "Xu and Bohnisch nonlinear responses" begin
    for model in (:xu,:bohnisch)
        cp = create_NonlinearWingPropellerProblem(linear_case_small(model))
        p = cp.reference.parameters
        # The hub sits one pylon length upstream of the elastic axis at the station.
        # AeroBeams rounds node coordinates to 1e-8 of the shortest element.
        _,geometry = CA._aero_geometry(cp,cp.eta,0.0)
        @test geometry.hubs[1] ≈ [first(p.xle_distribution) + p.reference_axis_fraction * first(p.chord) - p.L_pylon,
            p.propeller_span_positions[1],0.0] atol = 1e-8
        solve!(cp)
        s = cp.config.solver
        @test cp.completed
        @test maximum(cp.results[:geometry_residual]) <= s.geometry_tolerance
        @test maximum(cp.results[:load_residual]) <= s.load_tolerance
        @test maximum(cp.results[:mechanical_residual]) <= s.coupled_equilibrium_tolerance
        # The nose-up pulse pitches the nacelle nose up.
        @test cp.results[:rotor_angles][1,end] > 0
    end
end
