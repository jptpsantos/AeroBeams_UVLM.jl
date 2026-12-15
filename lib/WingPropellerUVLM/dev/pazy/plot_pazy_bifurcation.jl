# CSV-only plotting: this file does not load or run either aeroelastic solver.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/plot_pazy_bifurcation.jl
if !isdefined(@__MODULE__,:TimeDomainBifurcation)
    include(joinpath(@__DIR__,"..","..","examples","bifurcation","TimeDomainBifurcation.jl"))
end
using .TimeDomainBifurcation: plot_bifurcation
if !isdefined(@__MODULE__,:PazyBifurcationPlots)
    include(joinpath(@__DIR__,"PazyBifurcationPlots.jl"))
end
using .PazyBifurcationPlots: plot_pazy_bifurcation

# Bifurcation summaries to overlay; nothing takes the newest
# output/bifurcation/*/bifurcation_summary.csv. Incidence comes from each run's settings.txt.
summaryFiles = nothing

if isnothing(summaryFiles)
    summaryFiles = filter(isfile,joinpath.(readdir(joinpath(@__DIR__,"output","bifurcation"); join=true),
        "bifurcation_summary.csv"))
    isempty(summaryFiles) && error("No output/bifurcation/*/bifurcation_summary.csv found")
    summaryFiles = [last(sort(summaryFiles))]
end
paths = plot_pazy_bifurcation(abspath.(summaryFiles))
foreach(println,paths)
