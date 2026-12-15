# Plot the upsweep and downsweep envelopes of a stepped bifurcation run (CSV
# only; no solver is loaded or run). Every call writes to a new figure directory.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/plot_pazy_stepped_bifurcation.jl
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
if !isdefined(@__MODULE__,:PazySteppedBifurcationPlots)
    include(joinpath(@__DIR__,"PazySteppedBifurcationPlots.jl"))
end

# Run to plot
runDirectory = nothing # nothing: most recently written folder in output/bifurcation_stepped.

if isnothing(runDirectory)
    runs = filter(isdir,readdir(joinpath(@__DIR__,"output","bifurcation_stepped"); join=true))
    isempty(runs) && error("No run in output/bifurcation_stepped; run run_pazy_stepped_bifurcation.jl first")
    runDirectory = argmax(mtime,runs)
end
foreach(println,PazySteppedBifurcationPlots.plot_stepped_bifurcation(runDirectory))
