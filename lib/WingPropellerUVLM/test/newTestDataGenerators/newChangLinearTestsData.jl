# New reference data for changLinearTests.jl (package environment)
module NewChangLinearTestsData
include(joinpath(@__DIR__,"..","testData.jl"))

include_example("examples/changLinear/ChangLinearSingle.jl")
write_test_data(displacement, "changLinear/ChangLinearSingle", "displacement.txt")
write_test_data(couplingIterations, "changLinear/ChangLinearSingle", "coupling_iterations.txt")

include_example("examples/changLinear/ChangLinearTwin.jl")
write_test_data(displacement, "changLinear/ChangLinearTwin", "displacement.txt")
write_test_data(couplingIterations, "changLinear/ChangLinearTwin", "coupling_iterations.txt")
end
