# Plot the summary written by run_core_study.jl: wing lift, rotor CT and CQ
# against the fixed core radius, one line per mesh/time-step family, and the
# change from the reference mesh. Saved as core_study.png next to the summary.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/plot_core_study.jl

isinteractive() || get!(ENV,"GKSwstype","100")
using DelimitedFiles
import Plots

# Summary to plot: the newest core_study_* folder under output/
summaryFile = let folders = filter(isdir,readdir(joinpath(@__DIR__,"output"); join=true))
    joinpath(folders[argmax(mtime.(folders))],"core_study_summary.csv")
end
reference = (; wing_chordwise=10,prop_radial=10,prop_chordwise=10,azimuth_deg=5.0)

data,header = readdlm(summaryFile,','; header=true)
header = vec(header)
column(name) = data[:,findfirst(==(name),header)]
isfixed = startswith.(String.(column("core")),"r")
radius_mm = [f ? parse(Float64,c[2:end-2]) : NaN for (f,c) in zip(isfixed,String.(column("core")))]

families = [
    ("reference mesh",(; )),
    ("blade chordwise 5",(; prop_chordwise=5)),
    ("blade chordwise 15",(; prop_chordwise=15)),
    ("azimuth step 2.5°",(; azimuth_deg=2.5)),
]
function family_rows(change)
    target = merge(reference,change)
    return [i for i in axes(data,1) if isfixed[i] &&
        all(Float64(data[i,findfirst(==(String(k)),header)]) == Float64(v) for (k,v) in pairs(target))]
end

quantities = [("wing_Fz_N","Wing lift [N]"),("rotor1_CT","Rotor 1 CT"),("rotor1_CQ","Rotor 1 CQ")]
any(==("rotor2_CT"),header) && push!(quantities,("rotor2_CT","Rotor 2 CT"))
panels = map(quantities) do (name,label)
    p = Plots.plot(xlabel="Core radius [mm]",ylabel=label,xscale=:log10,legend=:best,legendfontsize=7)
    for (familyLabel,change) in families
        rows = family_rows(change)
        isempty(rows) && continue
        order = sortperm(radius_mm[rows])
        Plots.plot!(p,radius_mm[rows][order],Float64.(column(name)[rows][order]),marker=:circle,label=familyLabel,lw=2)
    end
    p
end
figure = Plots.plot(panels...,layout=(2,2),size=(1300,900),margin=5Plots.mm,
    plot_title=basename(dirname(summaryFile)))
outputFile = joinpath(dirname(summaryFile),"core_study.png")
Plots.savefig(figure,outputFile)
println("figure saved to $outputFile")

# Factor-law cases, printed against the reference fixed cores
for i in axes(data,1)
    isfixed[i] && continue
    println(rpad(String(column("core")[i]),22),"wing Fz = ",round(column("wing_Fz_N")[i]; digits=1),
        " N, rotor 1 CT = ",round(column("rotor1_CT")[i]; sigdigits=5),", CQ = ",round(column("rotor1_CQ")[i]; sigdigits=5))
end
