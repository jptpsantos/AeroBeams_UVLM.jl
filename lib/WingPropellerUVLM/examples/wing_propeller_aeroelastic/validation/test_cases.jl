using Test
include(joinpath(@__DIR__,"..","run_case.jl"))

@testset "Wing-propeller reference cases" begin
    config = wing_propeller_case_defaults()
    for (name,reference) in ((:bohnisch,bohnisch_case()),(:xu,xu_case()),(:chang,chang_case()))
        @testset "$name" begin
            run = run_wing_propeller_case(merge(config,(; configuration=name)))
            @test run.case.operating_condition == reference.operating_condition
            @test getproperty.(run.case.propellers,:attachment_node) ==
                  getproperty.(reference.propellers,:attachment_node)
            @test first(run.time) == 0
            @test last(run.time) == config.simulation.end_time_s
            @test all(>(0),run.time_steps)
            for history in (run.results.displacement_history,run.results.velocity_history,
                run.results.acceleration_history)
                @test length(history) == length(run.time)
                @test all(state -> all(isfinite,state),history)
            end
            rotor = only(run.case.propellers)
            grid = first(only(run.results.uvlm.grids_prop_ref))
            if name == :bohnisch
                @test rotor.attachment_node == 11
                @test rotor.beta75_deg == 40
                @test rad2deg(first(rotor.blade_twists)) ≈ -25
                @test only(run.results.structural.angular_speeds) ≈ 2500 * 2pi / 60
            elseif name == :xu
                @test rotor.beta75_deg == 35
                @test grid[2,1,1] ≈ 0.125
                @test grid[2,1,end] ≈ rotor.radius
            end
        end
    end
end
