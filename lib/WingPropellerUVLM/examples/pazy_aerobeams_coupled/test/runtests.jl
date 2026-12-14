using Test

# Keep standalone test options available, and restore ARGS when included from an IDE.
originalArgs = copy(ARGS)
fullSuite = "--full" in ARGS
testFiles = [
    "test_pazy_model_options.jl",
    "test_pazy_newton_roundoff.jl",
    "test_pazy_linear_structural_modes.jl",
    "test_pazy_linear_uvlm.jl",
    "test_pazy_linear_aeroelastic.jl",
    "test_coupling.jl",
    "verify_pazy_coupling.jl",
    "test_visualization.jl",
]
if fullSuite
    "--dynamic" in ARGS || push!(ARGS,"--dynamic")
    push!(testFiles,"test_static_uvlm.jl")
end
try
    @testset "Pazy case" begin
        for file in testFiles
            @testset "$file" begin
                println("Running ",file)
                # Each standalone script defines its own model helpers and constants.
                scope = Module(gensym(:PazyTest))
                Core.eval(scope,:(include(path::AbstractString) = Base.include($scope,path)))
                Base.include(scope,joinpath(@__DIR__,file))
            end
        end
    end
finally
    empty!(ARGS)
    append!(ARGS,originalArgs)
end
