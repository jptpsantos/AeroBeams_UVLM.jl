# Regression check of all cases against test/referenceData/regression.
# Each case runs in its own Julia process, in the environment it needs.
# From the repository root:
# julia lib/WingPropellerUVLM/test/regression/runtests.jl              (compare)
# julia lib/WingPropellerUVLM/test/regression/runtests.jl --generate   (save new reference data)

packageDirectory = normpath(joinpath(@__DIR__,"..",".."))
examplesDirectory = joinpath(packageDirectory,"examples")

# Case script and its project environment
cases = [
    ("chang_linear.jl",packageDirectory),
    ("xu_bohnisch.jl",packageDirectory),
    ("chang_nonlinear.jl",examplesDirectory),
    ("pazy.jl",examplesDirectory)]

failed = String[]
for (script,project) in cases
    println("Running $script")
    command = `$(Base.julia_cmd()) --project=$project $(joinpath(@__DIR__,script)) $ARGS`
    success(pipeline(command; stdout=stdout,stderr=stderr)) || push!(failed,script)
end
isempty(failed) ? println("All regression cases passed") : error("Regression cases failed: $(join(failed,", "))")
