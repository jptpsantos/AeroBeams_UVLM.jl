# Summarize the diagnostic histories of audit_pazy_failure.jl; does not rerun either solver.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/summarize_pazy_failure.jl
using DelimitedFiles,LinearAlgebra,Statistics
include(joinpath(@__DIR__,"..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMCoupling.jl"))
const Plots = AeroBeams.Plots

# Audit folders; nothing takes the newest output/failure_audit_*_loose or _strong.
looseFolder = nothing
strongFolder = nothing

function latest_failure_audit(mode)
    folders = filter(name -> startswith(name,"failure_audit_") && endswith(name,"_" * mode),
        readdir(joinpath(@__DIR__,"output")))
    isempty(folders) && error("No output/failure_audit_*_",mode," folder; run audit_pazy_failure.jl first")
    return joinpath(@__DIR__,"output",last(sort(folders)))
end

function load_history(folder)
    data,header = readdlm(joinpath(folder,"history.tsv"),'\t',Float64; header=true)
    return data
end

function summarize_history(io,data,name)
    println(io,"\n",name,": ",size(data,1)," accepted steps, last t=",data[end,1])
    println(
        io,
        "window_s | max mismatch/c | twist range_deg | max angular speed_rad/s | max nodal force_N | peak twist frequency_Hz | spectral power above 100Hz_fraction"
    )
    for (a,b) in ((0.0,0.5),(0.5,1.0),(1.0,1.5),(1.5,2.0),(2.0,2.5),(2.5,2.8),(2.8,3.01))
        ids = findall(t -> a <= t < b,data[:,1])
        length(ids) >= 20 || continue
        block = data[ids,:]
        y = block[:,3]
        n = length(y)
        t = block[:,1] .- mean(block[:,1])
        y = y - hcat(ones(n),t) * (hcat(ones(n),t) \ y)
        window = 0.5 .- 0.5 .* cos.(2pi .* (0:n-1) ./ (n - 1))
        power = abs2.(AeroBeams.FFTW.rfft(y .* window))
        frequency = collect(0:length(power)-1) ./ (n * median(diff(block[:,1])))
        peak = frequency[argmax(power[2:end])+1]
        fraction = sum(power[frequency.>100]) / sum(power[2:end])
        println(io,(a,b)," | ",maximum(block[:,4])," | ",extrema(block[:,3]),
            " | ",maximum(block[:,15])," | ",maximum(block[:,6])," | ",peak," | ",fraction)
    end
    println(io,"Surface area range: ",extrema(data[:,12]))
    println(io,"Minimum wake-panel area range: ",extrema(data[:,13]))
    println(io,"Maximum surface-motion speed: ",maximum(data[:,10]))
    println(io,"Maximum wake speed: ",maximum(data[:,11]))
    println(
        io,
        "Sum of displacement-based interface work differences (NOT a full energy balance): ",
        sum(data[:,19]),
        " J"
    )
end

function summarize_pazy_failure(looseFolder,strongFolder)
    loose,strong = load_history(looseFolder),load_history(strongFolder)
    report_path = joinpath(looseFolder,"comparison_summary.txt")
    open(report_path,"w") do io
        summarize_history(io,loose,"Loose")
        summarize_history(io,strong,"Strong")
    end
    print(read(report_path,String))
    Plots.gr()
    panels = []
    for (col,ylabel,title,logarithmic) in (
        (2,"Tip bending [m]","Wingtip bending",false),
        (3,"Tip twist [deg]","Wingtip twist",false),
        (4,"Mismatch / chord","Aerodynamic prediction versus solved geometry",true),
        (15,"Angular speed [rad/s]","Maximum beam angular speed",true),
        (9,"max |dGamma/dt|","Circulation-rate growth",true))
        p = Plots.plot(loose[:,1],logarithmic ? max.(loose[:,col],1e-14) : loose[:,col];
            label="Loose",color=:red,xlabel="Time [s]",ylabel,title,
            yscale=logarithmic ? :log10 : :identity,linewidth=1.2)
        Plots.plot!(p,strong[:,1],logarithmic ? max.(strong[:,col],1e-14) : strong[:,col];
            label="Strong",color=:blue,linewidth=1.2)
        push!(panels,p)
    end
    p = Plots.plot(loose[:,1],cumsum(loose[:,19]); label="Loose",color=:red,
        xlabel="Time [s]",ylabel="Cumulative difference [J]",
        title="Surface-increment work difference (diagnostic)",linewidth=1.2)
    Plots.plot!(p,strong[:,1],cumsum(strong[:,19]); label="Strong",color=:blue,linewidth=1.2)
    push!(panels,p)
    figure = Plots.plot(panels...; layout=(3,2),size=(1300,1000),margin=5Plots.mm,
        titlefontsize=10,guidefontsize=9,legendfontsize=8)
    path = joinpath(looseFolder,"coupling_comparison.png")
    Plots.savefig(figure,path)
    println("Saved ",path)
end
summarize_pazy_failure(isnothing(looseFolder) ? latest_failure_audit("loose") : looseFolder,
    isnothing(strongFolder) ? latest_failure_audit("strong") : strongFolder)
