# New reference data for changNonlinearTests.jl (examples environment: needs AeroBeams)
module NewChangNonlinearTestsData
include(joinpath(@__DIR__,"..","testData.jl"))

include_example("examples/changNonlinear/ChangNonlinear.jl")
write_test_data(t, "changNonlinear/ChangNonlinear", "time.txt")
write_test_data(eta, "changNonlinear/ChangNonlinear", "eta.txt")
write_test_data(nodeDisplacements, "changNonlinear/ChangNonlinear", "node_displacements.txt")
end
