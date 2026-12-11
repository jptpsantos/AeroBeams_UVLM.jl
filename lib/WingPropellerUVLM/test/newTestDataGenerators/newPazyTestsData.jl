# New reference data for pazyTests.jl (examples environment: needs AeroBeams)
module NewPazyTestsData
include(joinpath(@__DIR__,"..","testData.jl"))

include_example("examples/pazy/PazyStatic.jl")
write_test_data(tipDisplacement, "pazy/PazyStatic", "tip_displacement_A.txt")
write_test_data(tipTwist, "pazy/PazyStatic", "tip_twist_degrees.txt")
write_test_data(appliedNodalLoads, "pazy/PazyStatic", "applied_nodal_loads.txt")

include_example("examples/pazy/PazyDynamic.jl")
write_test_data(t, "pazy/PazyDynamic", "time.txt")
write_test_data(tipOutOfPlane, "pazy/PazyDynamic", "tip_out_of_plane.txt")
write_test_data(tipTwist, "pazy/PazyDynamic", "tip_twist_degrees.txt")
end
