# Needs AeroBeams: runtests.jl runs this file in the examples environment
module ChangNonlinearTests
using Test
include("testData.jl")

@testset "Chang nonlinear pitch impulse with one propeller" begin
    include_example("examples/changNonlinear/ChangNonlinear.jl")
    @test matches_test_data(t, "changNonlinear/ChangNonlinear", "time.txt")
    @test matches_test_data(eta, "changNonlinear/ChangNonlinear", "eta.txt")
    @test matches_test_data(nodeDisplacements, "changNonlinear/ChangNonlinear", "node_displacements.txt")
end

end
