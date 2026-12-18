# V-g flutter sweeps of the Pazy wing with a nacelle (native AeroBeams eigenvalue
# analysis, Indicial strip theory), with every flutter onset and offset.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy_propeller/run_flutter_vg.jl
#
# Same procedure as the AeroBeams example
# test/examples/eigenAeroelastic/PazyWingFlutterPitchRange.jl (create_Pazy, mode
# tracking, find_flutter), with the nominal mesh, the NACA 0018 Pazy airfoil and
# gravity off. The nacelle is a rigid, non-rotating point inertia on the wing node:
# no mount flexibility and no rotor aerodynamics. README.md discusses the results.

include(joinpath(@__DIR__,"PazyPropellerDesign.jl"))
using DelimitedFiles
using Plots

# Parameters
configurations = [:clean,:six_inch,:xu_scaled] # :clean, :six_inch (powered 6 in nacelle), :xu_scaled, :six_inch_unpowered
pitchAngles = [1.0,3.0] # deg, root pitch
speeds = vcat(1e-2,1.0:1.0:120.0) # m/s
stationNode = 5 # Nominal-mesh node of the nacelle (y = 0.153 m)
hubAheadOfLeadingEdge = 0.045 # m
trackedModes = 5
outputDirectory = joinpath(@__DIR__,"output")

pazy = pazy_geometry()
xHub = -(pazy.eaFromLE + hubAheadOfLeadingEdge)
sixInch = rotor(; name="6 in",diameter_m=6 * 0.0254,blades=3,chord_over_radius=0.17,pitch_over_diameter=1.3,
    mass_kg=0.0055,spin_inertia_kgm2=blade_set_spin_inertia(0.0055,3 * 0.0254))
nacelles = Dict(:clean => nothing,:six_inch => powered_nacelle(sixInch,xHub,pazy.eaFromLE),
    :six_inch_unpowered => windmilling_nacelle(sixInch,xHub,pazy.eaFromLE),:xu_scaled => XU_SCALED_NACELLE)
labels = Dict(:clean => "clean wing",:six_inch => "6 in powered nacelle (41.5 g)",
    :six_inch_unpowered => "6 in unpowered nacelle (21.5 g)",:xu_scaled => "Xu-scaled nacelle (49.1 g)")

mkpath(outputDirectory)
summary = Any[["configuration","pitch_deg","event","speed_mps","frequency_Hz","mode","tip_oop_percent"]]
for configuration in configurations, θ in pitchAngles
    t0 = time()
    sweep = pazy_flutter_sweep(nacelles[configuration],stationNode; pitch_deg=θ,speeds,modes=trackedModes)
    name = "vg_$(configuration)_pitch$(θ)"
    writedlm(joinpath(outputDirectory,name * ".csv"),
        vcat(permutedims(vcat("speed_mps","tip_oop_percent",["f$(k)_Hz" for k in 1:size(sweep.frequencies,1)],
            ["sigma$(k)_per_s" for k in 1:size(sweep.dampings,1)])),
            hcat(sweep.speeds,sweep.tip_oop,permutedims(sweep.frequencies),permutedims(sweep.dampings))),',')
    println("\n$(labels[configuration]), root pitch $(θ)° ($(round(time() - t0; digits=0)) s)")
    for (event,data) in (("onset",sweep.onset),("offset",sweep.offset)), k in eachindex(data.speed)
        push!(summary,[string(configuration),θ,event,data.speed[k],data.frequency[k],data.mode[k],data.tip_oop[k]])
        @printf("  %-6s mode %d: %6.1f m/s, %5.1f Hz, tip %5.1f %% semispan\n",event,data.mode[k],data.speed[k],
            data.frequency[k],data.tip_oop[k])
    end
    isempty(sweep.onset.speed) && println("  no flutter up to $(last(speeds)) m/s")
    # V-g figure
    gr()
    fPlot = plot(xlabel="Airspeed [m/s]",ylabel="Frequency [Hz]",legend=:topright,title="$(labels[configuration]), $(θ)°")
    gPlot = plot(xlabel="Airspeed [m/s]",ylabel="Real part of eigenvalue [1/s]",legend=false,ylims=(-15.0,5.0))
    for k in axes(sweep.frequencies,1)
        plot!(fPlot,sweep.speeds,sweep.frequencies[k,:]; label="mode $k",lw=2)
        plot!(gPlot,sweep.speeds,sweep.dampings[k,:]; lw=2)
    end
    hline!(gPlot,[0.0]; color=:black,lw=1)
    savefig(plot(fPlot,gPlot; layout=(2,1),size=(800,800)),joinpath(outputDirectory,name * ".png"))
end
writedlm(joinpath(outputDirectory,"vg_flutter_summary_" * join(configurations,"_") * ".csv"),permutedims(hcat(summary...)),',')
