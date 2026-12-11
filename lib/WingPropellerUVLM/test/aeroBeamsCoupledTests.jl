# Example tests that need AeroBeams (Chang nonlinear and Pazy).
# AeroBeams is in the examples environment, not in the package one, so outside it
# these tests run in a separate Julia process with that environment.
# Standalone, from the repository root:
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/test/aeroBeamsCoupledTests.jl

using Test

examplesProject = normpath(joinpath(@__DIR__,"..","examples","Project.toml"))
if normpath(something(Base.active_project(),"")) == examplesProject
    include("changNonlinearTests.jl")
    include("pazyTests.jl")
else
    @testset "AeroBeams-coupled examples (examples environment)" begin
        command = `$(Base.julia_cmd()) --project=$(dirname(examplesProject)) $(@__FILE__)`
        @test success(pipeline(command; stdout=stdout,stderr=stderr))
    end
end
