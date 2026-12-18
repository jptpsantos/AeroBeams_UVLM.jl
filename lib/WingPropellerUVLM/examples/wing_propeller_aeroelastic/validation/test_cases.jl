using Test,LinearAlgebra
import Random
import WingPropellerUVLM as UVLM
include(joinpath(@__DIR__,"..","src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic

# Settings of each case with a short simulation
short_run(parameters) = merge(parameters,(; simulation=merge(parameters.simulation,(; end_time_s=0.001))))

@testset "Wing-propeller reference cases" begin
    for (name,parameters,create_case) in ((:bohnisch,bohnisch_case_defaults(),create_Bohnisch),
        (:xu,xu_case_defaults(),create_Xu),(:chang,chang_case_defaults(),create_Chang))
        @testset "$name" begin
            parameters = short_run(parameters)
            run = solve!(create_WingPropellerProblem(create_case(parameters),parameters))
            reference = create_case()
            @test run.case.operating_condition == reference.operating_condition
            @test getproperty.(run.case.propellers,:attachment_node) ==
                  getproperty.(reference.propellers,:attachment_node)
            @test first(run.time) == 0
            @test last(run.time) == parameters.simulation.end_time_s
            @test all(>(0),run.time_steps)
            for history in (run.results.displacement_history,run.results.velocity_history,
                run.results.acceleration_history)
                @test length(history) == length(run.time)
                @test all(state -> all(isfinite,state),history)
            end
            if name == :bohnisch
                rotor = only(run.case.propellers)
                @test rotor.attachment_node == 11
                @test rotor.beta75_deg ≈ 37.56787710580954
                @test rad2deg(first(rotor.blade_twists)) ≈ rotor.beta75_deg-65
                @test only(run.results.aerodynamic.last_kinematics[].hubs) -
                      only(run.results.aerodynamic.last_kinematics[].attachments) ≈
                      [-0.6,0,0] atol=1e-4
                @test only(run.results.structural.angular_speeds) ≈ 2500 * 2pi / 60
            elseif name == :xu
                rotor = only(run.case.propellers)
                grid = first(only(run.results.uvlm.grids_prop_ref))
                @test rotor.beta75_deg == 35
                @test grid[2,1,1] ≈ 0.125
                @test grid[2,1,end] ≈ rotor.radius
                # Hub 1.16 m ahead of the pivot on the elastic axis (Xu Table 9.4)
                @test only(run.results.aerodynamic.last_kinematics[].hubs) -
                      only(run.results.aerodynamic.last_kinematics[].attachments) ≈
                      [-1.16,0,0] atol=1e-3
            elseif name == :chang
                @test getproperty.(run.case.propellers,:attachment_node) == [14,26]
                @test run.case.solver_options.coupling_scheme == :implicit_predictor_corrector
                # Hub one pylon length (5.6 ft) ahead of the attachment, as in chang_linear_aeroelastic
                kinematics = run.results.aerodynamic.last_kinematics[]
                for index in eachindex(kinematics.hubs)
                    @test kinematics.hubs[index] - kinematics.attachments[index] ≈
                          [-5.6 * 0.3048,0,0] atol=1e-3
                end
            end
        end
    end
end

@testset "Analytic surface velocities are the time derivative of the surfaces" begin
    W = WingPropellerAeroelastic
    points(surface) = [f(panel) for panel in surface for f in (UVLM.controlpoint,
        UVLM.top_center,UVLM.bottom_center,UVLM.left_center,UVLM.right_center)]
    rng = Random.MersenneTwister(3)
    for (name,parameters,create_case) in ((:xu,xu_case_defaults(),create_Xu),
        (:chang,chang_case_defaults(),create_Chang))
        @testset "$name" begin
            parameters = short_run(parameters)
            problem = create_WingPropellerProblem(create_case(parameters),parameters)
            (; case,structural,uvlm) = problem
            q = 0.02 .* randn(rng,structural.ndof_free)
            q_dot = randn(rng,structural.ndof_free)
            t,h = 0.0123,1e-6
            surfaces_at(s) = begin
                W._update_general_uvlm_geometry!(case,structural,uvlm,q .+ s .* q_dot,t + s,uvlm.fcore)
                [points(surface) for surface in uvlm.system.surfaces]
            end
            plus,minus = surfaces_at(h),surfaces_at(-h)
            panels = W._general_uvlm_velocity_panels(uvlm,
                W._general_uvlm_surface_velocities(case,structural,uvlm,q,q_dot,t))
            scale = maximum(norm,reduce(vcat,points.(panels)))
            @test scale > 1
            for i in eachindex(panels)
                @test maximum(norm.(points(panels[i]) .- (plus[i] .- minus[i]) ./ (2h))) < 1e-6 * scale
            end
        end
    end
end

@testset "Analytic surface velocity runs" begin
    for (name,parameters,create_case) in ((:xu,xu_case_defaults(),create_Xu),
        (:chang,chang_case_defaults(),create_Chang))
        @testset "$name ($(parameters.coupling.scheme))" begin
            parameters = short_run(parameters)
            parameters = merge(parameters,(; coupling=merge(parameters.coupling,(; surface_velocity=:analytic))))
            run = solve!(create_WingPropellerProblem(create_case(parameters),parameters))
            @test run.case.solver_options.surface_velocity == :analytic
            @test all(state -> all(isfinite,state),run.results.displacement_history)
        end
    end
    parameters = short_run(xu_case_defaults())
    parameters = merge(parameters,(; coupling=merge(parameters.coupling,(; surface_velocity=:centered))))
    @test_throws ArgumentError create_WingPropellerProblem(create_Xu(parameters),parameters)
end

@testset "Editable Bohnisch settings" begin
    defaults = bohnisch_case_defaults()
    config = merge(defaults,(;
        wing=merge(defaults.wing,(; chord_m=1.4,semispan_m=6.0)),
        propeller=merge(defaults.propeller,(; rpm=2300.0,trim_condition=nothing,beta75_deg=42.0,radius_m=0.95)),
        simulation=merge(defaults.simulation,(; freestream_speed_mps=95.0)),
        structural=merge(defaults.structural,(; pitch_stiffness_nm_per_rad=40000.0))))
    case = create_Bohnisch(config)
    rotor = only(case.propellers)
    @test case.operating_condition.freestream_speed == 95
    @test case.wing.geometry.root_chord == 1.4
    @test last(case.wing.span_nodes) == 6
    @test rotor.rpm == 2300
    @test rotor.radius == 0.95
    @test rotor.beta75_deg == 42
    @test rotor.pitch_stiffness == 40000
    @test case.aerodynamic.hub_offset[1] == -0.4
    @test only(create_Bohnisch(defaults).propellers).beta75_deg ≈ 37.56787710580954
end

@testset "Bohnisch tractor trim interpolation" begin
    case = create_Bohnisch(; trim_condition=:thrusting)
    intermediate = case_at_airspeed(case,127.5)
    expectedPitch = (39.15201310577467 + 40.19802839209166) / 2
    @test only(intermediate.propellers).beta75_deg ≈ expectedPitch
    @test only(intermediate.propellers).rpm == 2500
    @test only(case_at_airspeed(case_at_airspeed(intermediate,150),127.5).propellers).blade_twists ≈
          only(intermediate.propellers).blade_twists
    @test only(case_at_airspeed(case,100).propellers).beta75_deg ≈ 33.377127168892365
    @test_throws ArgumentError case_at_airspeed(case,151)
end

@testset "Trimmed total structural load schedule" begin
    T = 0.04 # Rotor revolution period
    excitation = (; impulse_start_s=0.3,trim_average_revolutions=1.0,
        static_deflection_updates=2,deflection_ramp_revolutions=1.0)
    schedule = WingPropellerAeroelastic.static_trim_schedule(excitation,T)
    @test schedule.release_time == 0.3
    @test length(schedule.windows) == 2
    @test first(schedule.windows).average_start ≈ 0.3 - 4T
    @test first(schedule.windows).average_end ≈ 0.3 - 3T
    @test first(schedule.windows).ramp_end ≈ last(schedule.windows).average_start
    @test last(schedule.windows).ramp_end ≈ 0.3
    @test isempty(WingPropellerAeroelastic.static_trim_schedule(
        merge(excitation,(; static_deflection_updates=0)),T).windows)
    @test_throws ArgumentError WingPropellerAeroelastic.static_trim_schedule(
        merge(excitation,(; impulse_start_s=0.1)),T)

    # Ramp: ends at rest, velocity and acceleration are its time derivatives
    q_a,q_b = [0.0,1.0],[2.0,-1.0]
    ramp(t) = WingPropellerAeroelastic.smooth_ramp_state(q_a,q_b,0.1,0.3,t)
    @test ramp(0.05).displacement == q_a && iszero(ramp(0.05).velocity)
    @test ramp(0.35).displacement ≈ q_b && iszero(ramp(0.35).velocity)
    h = 1e-6
    @test ramp(0.17).velocity ≈ (ramp(0.17 + h).displacement .- ramp(0.17 - h).displacement) ./ 2h rtol=1e-6
    @test ramp(0.17).acceleration ≈ (ramp(0.17 + h).velocity .- ramp(0.17 - h).velocity) ./ 2h rtol=1e-5
end
