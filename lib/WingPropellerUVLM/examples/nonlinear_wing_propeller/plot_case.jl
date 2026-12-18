# Plot a history CSV of run_case.jl in the style of the linear Chang plot
# (chang_linear_aeroelastic/src/chang_plotting.jl, single-propeller layout).
#
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/plot_case.jl
#
# The linear model subtracts the trim loads, so its histories oscillate about
# zero. The nonlinear wing starts from its mean (loaded) equilibrium. To match
# the linear plots, tip displacement and twist are shown as changes from the
# first sample (the mean-equilibrium state). The mean values are printed.

using DelimitedFiles
using Plots

# History and axes
historyFile = nothing # nothing: the newest output/*_history.csv
timeLimit = nothing # s; nothing: the whole history
spanLength = nothing # m, for the tip displacement in % span; nothing: distance of the first tip sample from the root
minimumLimits = nothing # Smallest half-ranges of the four panels (% span, deg, deg, deg), e.g. the linear
                        # Chang plots (0.3,0.2,7.5,7.5); nothing: fitted to the response.

function plot_history(path; time_limit_s=nothing,span_length=nothing,minimum_limits=nothing,
    output_path=replace(path,"_history.csv" => "_history_linear_style.png"))
    data,header = readdlm(path,','; header=true)
    column(name) = Float64.(data[:,findfirst(==(name),vec(header))])
    time = column("time_s")
    tipY = column("tip_y_m")
    tipZ = column("tip_z_m")
    tipTwist = column("tip_twist_deg")
    pitch = column("rotor1_pitch_deg")
    yaw = column("rotor1_yaw_deg")
    span = something(span_length,hypot(tipY[1],tipZ[1]))
    println("mean-equilibrium tip z = $(tipZ[1]) m ($(100 * tipZ[1] / span) % span), ",
        "tip twist = $(tipTwist[1]) deg")
    timeLimit = isnothing(time_limit_s) ? last(time) : Float64(time_limit_s)

    common_style = (
        linewidth=6,
        color=:black,
        tickfontsize=20,
        labelfontsize=24,
        left_margin=22Plots.mm,
        bottom_margin=12Plots.mm,
        top_margin=5Plots.mm,
        right_margin=5Plots.mm,
        grid=false,
        label=false,
        xlims=(0.0,timeLimit)
    )
    # Symmetric limits: the minimum half-range, widened only if the response exceeds it.
    minimums = something(minimum_limits,(0.0,0.0,0.0,0.0))
    limits(values,default) = (bound = max(default,1.1 * maximum(abs,values),eps()); (-bound,bound))
    displacement = (tipZ .- tipZ[1]) ./ span .* 100
    twist = tipTwist .- tipTwist[1]
    panels = [
        plot(time,displacement; ylabel="Tip displacement (%)",
            ylims=limits(displacement,minimums[1]),common_style...),
        plot(time,twist; ylabel="Tip twist angle (deg)",
            ylims=limits(twist,minimums[2]),common_style...),
        plot(time,pitch; ylabel="Propeller pitch (deg)",
            ylims=limits(pitch,minimums[3]),common_style...),
        plot(time,yaw; xlabel="Time (s)",ylabel="Propeller yaw (deg)",
            ylims=limits(yaw,minimums[4]),common_style...)
    ]
    figure = plot(panels...; layout=(4,1),size=(1000,2000))
    savefig(figure,output_path)
    println("Time-history plot written to $output_path")
    return figure
end

if isnothing(historyFile)
    histories = filter(endswith("_history.csv"),readdir(joinpath(@__DIR__,"output"); join=true))
    isempty(histories) && error("No output/*_history.csv; run run_case.jl first")
    historyFile = argmax(mtime,histories)
end
plot_history(historyFile; time_limit_s=timeLimit,span_length=spanLength,minimum_limits=minimumLimits)
