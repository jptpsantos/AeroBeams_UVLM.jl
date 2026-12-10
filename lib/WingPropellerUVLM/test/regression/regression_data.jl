# Reference results that every cleanup phase must reproduce.
# A case script computes its outputs, then calls check_regression_data.
# With "--generate" in ARGS the outputs are written as the new reference instead.

using DelimitedFiles
using Test

# Same tolerances and comparison as AeroBeams' test/testData.jl (local, non-CI values)
SELFatol = 1e-6
SELFrtol = 1e-4

referenceDirectory = joinpath(@__DIR__,"..","referenceData","regression")

# One row per entry of a vector of states, as in AeroBeams' test_data_matrix
regression_matrix(data::Number) = reshape([Float64(data)],1,1)
regression_matrix(data::AbstractArray{<:Number}) = ndims(data) <= 2 ? Float64.(reshape(data,size(data,1),size(data,2))) : reshape(Float64.(vec(data)),:,1)
regression_matrix(data::AbstractVector{<:AbstractVector}) = Float64.(permutedims(reduce(hcat,data)))

function check_regression_data(caseName,outputs; generate=("--generate" in ARGS))
    caseDirectory = joinpath(referenceDirectory,caseName)
    if generate
        mkpath(caseDirectory)
        for (name,data) in outputs
            writedlm(joinpath(caseDirectory,name * ".txt"),regression_matrix(data))
        end
        println("Saved reference data of $caseName in $caseDirectory")
        return nothing
    end
    @testset "$caseName" begin
        for (name,data) in outputs
            reference = readdlm(joinpath(caseDirectory,name * ".txt"),Float64)
            actual = regression_matrix(data)
            @test size(actual) == size(reference) && isapprox(actual,reference; atol=SELFatol,rtol=SELFrtol,nans=true)
        end
    end
    return nothing
end
