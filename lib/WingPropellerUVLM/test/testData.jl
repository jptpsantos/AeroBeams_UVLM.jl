# Test data helpers, as in AeroBeams' test/testData.jl.
# Each *Tests.jl file is a module that includes this file, so the example scripts
# it runs (one module per file) cannot clash with those of another file.

using DelimitedFiles

# Flag to run plot/visualization sections inside example scripts
runExamplePlots = false

# Flag for CI
is_ci = get(ENV,"CI","false") == "true" || get(ENV,"GITHUB_ACTIONS","false") == "true"

# Default tolerances for self-comparison
SELFatol = is_ci ? 1e-4 : 1e-6
SELFrtol = is_ci ? 1e-2 : 1e-4

# Nested results use one row per entry (e.g. one row per time step)
test_data_matrix(data::Number) = reshape([data],1,1)
test_data_matrix(data::AbstractArray{<:Number}) = ndims(data) <= 2 ? reshape(data,size(data,1),size(data,2)) : reshape(vec(data),:,1)

_flatten_test_data(data::Number) = [Float64(data)]
_flatten_test_data(data::AbstractArray{<:Number}) = Float64.(vec(data))
function _flatten_test_data(data::AbstractArray{<:AbstractArray})
    flattened = Float64[]
    for nestedData in data
        append!(flattened,_flatten_test_data(nestedData))
    end
    return flattened
end

function test_data_matrix(data::AbstractArray{<:AbstractArray})
    flattened = [_flatten_test_data(row) for row in vec(data)]
    isempty(flattened) && return reshape(Float64[],0,0)
    maxLength = maximum(length.(flattened))
    matrix = fill(NaN,length(flattened),maxLength)
    for i in eachindex(flattened)
        matrix[i,1:length(flattened[i])] .= flattened[i]
    end
    return matrix
end

# Reference data of an example: test/newTestDataGenerators/<example>/<filename>
test_data_path(example,filename) = joinpath(@__DIR__,"newTestDataGenerators",example,filename)

# Helper function to match test data against reference data
function matches_test_data(data,example,filename; atol=SELFatol,rtol=SELFrtol)
    path = test_data_path(example,filename)
    isfile(path) || throw(ArgumentError("Reference data file not found: $path"))
    # DelimitedFiles cannot read an empty file
    if filesize(path) == 0
        return isempty(data)
    end
    reference = readdlm(path,Float64)
    actual = test_data_matrix(data)
    return size(actual) == size(reference) && isapprox(actual,reference; atol,rtol,nans=true)
end

# Helper function to save new reference data (used by newTestDataGenerators)
function write_test_data(data,example,filename)
    path = test_data_path(example,filename)
    mkpath(dirname(path))
    writedlm(path,test_data_matrix(data))
    return path
end

# Include helper for example scripts (path relative to test/), with optional skipping of plot/visualization sections
function include_example(path::AbstractString)
    sourcePath = joinpath(@__DIR__,path)
    if !runExamplePlots
        sourceCode = read(sourcePath,String)
        markerMatch = findfirst(r"(?m)^##\s*(Plots|Plot|Visualization)\b",sourceCode)
        if markerMatch !== nothing
            sourceCode = sourceCode[1:prevind(sourceCode,first(markerMatch))]
            return Base.include_string(@__MODULE__,sourceCode,sourcePath)
        end
    end
    return Base.include(@__MODULE__,sourcePath)
end
