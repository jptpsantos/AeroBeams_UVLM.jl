# Plot the time histories saved by run_case.jl in the format of
# chang_linear_aeroelastic (plot_chang_time_histories). run_case.jl calls
# plot_history at the end of each run; run this file alone to plot a saved CSV again.
# From the repository root:
# julia lib/WingPropellerUVLM/examples/wing_propeller_aeroelastic/plot_case.jl
# (the newest *_history.csv under output/), or give the CSV file:
# julia lib/WingPropellerUVLM/examples/wing_propeller_aeroelastic/plot_case.jl "path/to/history.csv"
# Needs Plots in the global Julia environment.

isinteractive() || get!(ENV,"GKSwstype","100") # Save without opening a window
using DelimitedFiles
import Plots
include(joinpath(@__DIR__,"..","chang_linear_aeroelastic","src","chang_plotting.jl"))

"""
    plot_history(inputFile; time_limit_s=nothing)

Plot a history CSV of run_case.jl with `plot_chang_time_histories` and save it
as a PNG next to the CSV. The first line of the CSV gives the span and the
propeller attachment stations. Default time limit: the end of the history.
"""
function plot_history(inputFile; time_limit_s=nothing)
    metadata = Dict(split.(split(lstrip(readline(inputFile),'#')),'='))
    span_length = parse(Float64,metadata["span_m"])
    propeller_eta = parse.(Float64,split(metadata["propeller_eta"],','))
    data,header = readdlm(inputFile,','; header=true,comments=true)
    header = vec(header)
    column(name) = data[:,findfirst(==(name),header)]
    time = column("time_s")
    propellerIndices = eachindex(propeller_eta)
    return plot_chang_time_histories(
        time,
        column("tip_displacement_m"),
        deg2rad.(column("tip_twist_deg")),
        [deg2rad.(column("propeller_$(i)_pitch_deg")) for i in propellerIndices],
        [deg2rad.(column("propeller_$(i)_yaw_deg")) for i in propellerIndices],
        propeller_eta;
        span_length,
        time_limit_s=something(time_limit_s,last(time)),
        output_path=replace(inputFile,r"\.csv$" => ".png")
    )
end

# Run as a script: plot the given CSV or the newest one under output/
if abspath(PROGRAM_FILE) == @__FILE__
    historyFiles = [joinpath(folder,file) for (folder,_,files) in walkdir(joinpath(@__DIR__,"output"))
                    for file in files if endswith(file,"_history.csv")]
    isempty(ARGS) && isempty(historyFiles) && error("No *_history.csv under ",
        joinpath(@__DIR__,"output"),": run run_case.jl first.")
    plot_history(isempty(ARGS) ? argmax(mtime,historyFiles) : ARGS[1])
end
