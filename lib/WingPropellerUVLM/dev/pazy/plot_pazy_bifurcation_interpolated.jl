# Interpolated bifurcation envelopes from saved bifurcation runs (CSV only; no
# solver is loaded or run). Every call writes to a new directory.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/plot_pazy_bifurcation_interpolated.jl
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
if !isdefined(@__MODULE__,:PazyInterpolatedBifurcation)
    include(joinpath(@__DIR__,"PazyInterpolatedBifurcation.jl"))
end
using .PazyInterpolatedBifurcation

# Runs to plot
summaryFiles = nothing # nothing: newest output/bifurcation/*/bifurcation_summary.csv. Several paths are overlaid.
allRuns = false # true: separate figures for every saved run (summaryFiles is ignored).

if allRuns
    paths = PazyInterpolatedBifurcation.saved_summaries()
    isempty(paths) && error("No saved summaries found")
    mkpath(PazyInterpolatedBifurcation.OUTPUT_ROOT)
    root = mktempdir(PazyInterpolatedBifurcation.OUTPUT_ROOT; prefix="all_cases_",cleanup=false)
    for path in paths
        result = plot_interpolated_bifurcation(path; output_directory=joinpath(root,basename(dirname(path))))
        println(result.output_directory)
    end
else
    if isnothing(summaryFiles)
        paths = PazyInterpolatedBifurcation.saved_summaries()
        isempty(paths) && error("No saved summaries found")
        summaryFiles = last(paths)
    end
    result = plot_interpolated_bifurcation(summaryFiles)
    foreach(println,result.paths)
end
