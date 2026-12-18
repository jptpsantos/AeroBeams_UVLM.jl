using Test,LinearAlgebra
include(joinpath(@__DIR__,"..","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
c = reference_parameters(:chang)
c = merge(
    c,
    (wing=merge(c.wing,(spanwise_panels=4,chordwise_panels=2)),
        propeller=merge(c.propeller,(attachment_eta=[0.5],radial_panels=2,chordwise_panels=2)),
        simulation=merge(c.simulation,(end_time_s=0.01,azimuth_step_deg=5.0)),
        wake=merge(c.wake,(maximum_rows_wing=12,maximum_rows_propeller=12)),
        initialization=merge(
            c.initialization,
            (mode=:mean_equilibrium,relaxation=1.0,maximum_iterations=12,
                minimum_revolutions=3,maximum_revolutions=10,periodic_load_tolerance=2e-3)
        ),
        excitation=merge(c.excitation,(impulse_magnitude_nm=0.0,)),
        output=merge(c.output,(label="verification_mean_equilibrium",write_results=true,plot_results=true)))
)
@testset "Mean-loaded nonlinear equilibrium and developed-wake response" begin
    cp = solve!(create_NonlinearWingPropellerProblem(c))
    @test cp.completed
    @test haskey(cp.results,:mean_equilibrium)
    @test cp.phase_time_offset > 0
    @test abs(cp.results[:node_positions][3,cp.wing.wing_node_count,1]) > 1e-8
    @test cp.results[:mean_equilibrium].periodic_load_error <= c.initialization.periodic_load_tolerance
    @test maximum(cp.results[:load_residual]) <= c.solver.load_tolerance
    @test isfile(cp.results[:paths].history)
end
