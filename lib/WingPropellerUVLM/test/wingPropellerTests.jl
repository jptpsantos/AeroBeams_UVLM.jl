module WingPropellerTests
using Test
include("testData.jl")

@testset "Xu wing-propeller response from rest" begin
    include_example("examples/wingPropeller/XuWingPropeller.jl")
    @test matches_test_data(t, "wingPropeller/XuWingPropeller", "time.txt")
    @test matches_test_data(displacement, "wingPropeller/XuWingPropeller", "displacement.txt")
    @test matches_test_data(velocity, "wingPropeller/XuWingPropeller", "velocity.txt")
end

@testset "Bohnisch wing-propeller response from rest at fixed blade pitch" begin
    include_example("examples/wingPropeller/BohnischWingPropeller.jl")
    @test matches_test_data(t, "wingPropeller/BohnischWingPropeller", "time.txt")
    @test matches_test_data(displacement, "wingPropeller/BohnischWingPropeller", "displacement.txt")
    @test matches_test_data(velocity, "wingPropeller/BohnischWingPropeller", "velocity.txt")
end

end
