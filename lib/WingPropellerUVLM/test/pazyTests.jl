# Needs AeroBeams: runtests.jl runs this file in the examples environment
module PazyTests
using Test
include("testData.jl")

@testset "Pazy wing static equilibrium" begin
    include_example("examples/pazy/PazyStatic.jl")
    @test matches_test_data(tipDisplacement, "pazy/PazyStatic", "tip_displacement_A.txt")
    @test matches_test_data(tipTwist, "pazy/PazyStatic", "tip_twist_degrees.txt")
    @test matches_test_data(appliedNodalLoads, "pazy/PazyStatic", "applied_nodal_loads.txt")
end

@testset "Pazy wing response to an airspeed ramp and a tip pulse" begin
    include_example("examples/pazy/PazyDynamic.jl")
    @test matches_test_data(t, "pazy/PazyDynamic", "time.txt")
    @test matches_test_data(tipOutOfPlane, "pazy/PazyDynamic", "tip_out_of_plane.txt")
    @test matches_test_data(tipTwist, "pazy/PazyDynamic", "tip_twist_degrees.txt")
end

end
