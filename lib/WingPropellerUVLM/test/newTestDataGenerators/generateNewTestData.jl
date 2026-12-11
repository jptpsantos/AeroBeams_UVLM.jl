# Generate new reference data for the example tests, overwriting the current files.
# Only do this when a change of results is intended, and check the change first.
# From the repository root:
# julia lib/WingPropellerUVLM/test/newTestDataGenerators/generateNewTestData.jl
# Each generator runs in its own Julia process, in the environment it needs.

packageDirectory = normpath(joinpath(@__DIR__,"..",".."))
examplesDirectory = joinpath(packageDirectory,"examples")

generators = [
    ("newWingPropellerTestsData.jl",packageDirectory),
    ("newChangLinearTestsData.jl",packageDirectory),
    ("newChangNonlinearTestsData.jl",examplesDirectory),
    ("newPazyTestsData.jl",examplesDirectory)]

for (script,project) in generators
    println("Running $script")
    run(`$(Base.julia_cmd()) --project=$project $(joinpath(@__DIR__,script))`)
end
println("New test data generated")
