# New reference data for wingPropellerTests.jl (package environment)
module NewWingPropellerTestsData
include(joinpath(@__DIR__,"..","testData.jl"))

include_example("examples/wingPropeller/XuWingPropeller.jl")
write_test_data(t, "wingPropeller/XuWingPropeller", "time.txt")
write_test_data(displacement, "wingPropeller/XuWingPropeller", "displacement.txt")
write_test_data(velocity, "wingPropeller/XuWingPropeller", "velocity.txt")

include_example("examples/wingPropeller/BohnischWingPropeller.jl")
write_test_data(t, "wingPropeller/BohnischWingPropeller", "time.txt")
write_test_data(displacement, "wingPropeller/BohnischWingPropeller", "displacement.txt")
write_test_data(velocity, "wingPropeller/BohnischWingPropeller", "velocity.txt")
end
