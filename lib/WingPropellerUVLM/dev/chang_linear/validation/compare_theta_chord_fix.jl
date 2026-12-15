# Compare the twin-propeller response before and after the 2026-12-09
# theta_chord sign fix (THETA_CHORD_SIGN_FIX.md).
#
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/validation/compare_theta_chord_fix.jl
#
# Both CSV files are history files written by run_chang_linear_aeroelastic.jl.

using DelimitedFiles
using Printf
using LinearAlgebra
# Plots lives in the examples environment; the library project keeps it optional.
push!(LOAD_PATH,normpath(joinpath(@__DIR__,"..","..","..","examples")))
using Plots
pop!(LOAD_PATH)

# Histories written by run_chang_linear_aeroelastic.jl (THETA_CHORD_SIGN_FIX.md) and output folder
caseOutput = joinpath(@__DIR__,"..","..","..","examples","chang_linear_aeroelastic","output")
legacyFile = joinpath(caseOutput,"twin_propeller",
    "chang_linear_imperial_uvlm_BD_82.0mps_1232.63301527rpm_interaction_off_history.csv")
correctedFile = nothing # Set to the corrected history CSV.
outputDirectory = joinpath(caseOutput,"tcf","comparison")

function read_history(path)
    data,header = readdlm(path,','; header=true)
    numeric = Dict{String,Vector{Float64}}()
    for (k,name) in enumerate(vec(header))
        all(x -> x isa Real,data[:,k]) && (numeric[String(name)] = Float64.(data[:,k]))
    end
    return numeric
end

function window_rms(t,x,windowLength)
    centers,values = Float64[],Float64[]
    t0 = t[1]
    while t0 + windowLength <= t[end]
        mask = (t .>= t0) .& (t .< t0 + windowLength)
        push!(centers,t0 + windowLength / 2)
        push!(values,sqrt(sum(abs2,x[mask] .- sum(x[mask]) / count(mask)) / count(mask)))
        t0 += windowLength
    end
    return centers,values
end

# Least-squares slope of log(window RMS): an observed growth exponent [1/s].
function growth_rate(t,x; windowLength=0.25)
    centers,values = window_rms(t,x,windowLength)
    keep = values .> 0
    A = hcat(ones(count(keep)),centers[keep])
    return (A \ log.(values[keep]))[2]
end

# Frequency of the largest DFT peak of the de-meaned signal on a fine grid.
function dominant_frequency(t,x; frequencies=0.5:0.01:30.0)
    y = x .- sum(x) / length(x)
    amplitude = [abs(sum(y .* cis.(-2pi * f .* t))) for f in frequencies]
    return frequencies[argmax(amplitude)]
end

function compare_theta_chord_fix(legacyPath,correctedPath,outputDirectory)
    legacy,corrected = read_history(legacyPath),read_history(correctedPath)
    signals = [
        ("tip_displacement_m","tip displacement [m]"),
        ("tip_twist_deg","tip twist [deg]"),
        ("propeller_1_pitch_deg","P1 pitch [deg]"),
        ("propeller_1_yaw_deg","P1 yaw [deg]"),
        ("propeller_1_attachment_wing_twist_deg","P1 attachment twist [deg]"),
        ("propeller_2_pitch_deg","P2 pitch [deg]"),
        ("propeller_2_yaw_deg","P2 yaw [deg]"),
        ("propeller_2_attachment_wing_twist_deg","P2 attachment twist [deg]")
    ]
    t = legacy["time_s"]
    length(t) == length(corrected["time_s"]) && maximum(abs.(t .- corrected["time_s"])) < 1e-12 ||
        error("the two histories do not share the same time vector")
    late = t .>= 1.0   # after the pulse (ends near 0.3 s) and the initial transient

    rows = String[]
    push!(rows,"| Signal | max abs, legacy | max abs, corrected | change | max abs diff / max legacy | " *
        "growth legacy [1/s] | growth corrected [1/s] | f legacy [Hz] | f corrected [Hz] |")
    push!(rows,"|---|---|---|---|---|---|---|---|---|")
    for (key,label) in signals
        a,b = legacy[key],corrected[key]
        maxA,maxB = maximum(abs,a),maximum(abs,b)
        push!(rows,@sprintf("| %s | %.5g | %.5g | %+.2f%% | %.2f%% | %.3f | %.3f | %.2f | %.2f |",
            label,maxA,maxB,100 * (maxB - maxA) / maxA,100 * maximum(abs,b .- a) / maxA,
            growth_rate(t[late],a[late]),growth_rate(t[late],b[late]),
            dominant_frequency(t[late],a[late]),dominant_frequency(t[late],b[late])))
    end
    table = join(rows,"\n")
    mkpath(outputDirectory)
    write(joinpath(outputDirectory,"theta_chord_fix_comparison.md"),table * "\n")
    println(table)

    panels = map(signals) do (key,label)
        plot(t,legacy[key]; label="legacy (old element)",xlabel="t [s]",ylabel=label,
            lw=1.0,color=:gray)
    end
    for (panel,(key,_)) in zip(panels,signals)
        plot!(panel,t,corrected[key]; label="corrected",lw=1.0,color=:red)
    end
    figure = plot(panels...; layout=(4,2),size=(1300,1200),legendfontsize=6,guidefontsize=8)
    savefig(figure,joinpath(outputDirectory,"theta_chord_fix_comparison.png"))
    return table
end

isnothing(correctedFile) && error("Set correctedFile to the corrected history CSV")
compare_theta_chord_fix(legacyFile,correctedFile,outputDirectory)
