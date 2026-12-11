module ChangLinearTests
using Test
include("testData.jl")

@testset "Chang linear pitch impulse with one propeller" begin
    include_example("examples/changLinear/ChangLinearSingle.jl")
    @test matches_test_data(displacement, "changLinear/ChangLinearSingle", "displacement.txt")
    @test matches_test_data(couplingIterations, "changLinear/ChangLinearSingle", "coupling_iterations.txt")
end

@testset "Chang linear pitch impulse with two propellers" begin
    include_example("examples/changLinear/ChangLinearTwin.jl")
    @test matches_test_data(displacement, "changLinear/ChangLinearTwin", "displacement.txt")
    @test matches_test_data(couplingIterations, "changLinear/ChangLinearTwin", "coupling_iterations.txt")
end

end
