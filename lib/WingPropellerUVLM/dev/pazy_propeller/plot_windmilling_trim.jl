# Windmilling blade angle beta75 against the advance ratio J for the Bohnisch-type
# Pazy rotor (trim table of examples/nonlinear_wing_propeller), with the ideal helix
# angle, the full-scale Bohnisch case trim at 2,500 rpm, and the 8,000 rpm operating
# points of the Pazy case. Writes output/windmilling_trim.png.

using DelimitedFiles,Plots,Printf

# Parameters
rpm = 8000.0                         # Pazy case rotor speed
speeds = 20.0:10.0:80.0              # airspeeds marked on the curve (m/s)
referenceSpeed = 40.0                # constant-pitch reference airspeed (m/s)
radius = 3 * 0.0254                  # Pazy rotor radius (m)

root = joinpath(@__DIR__,"..","..","examples")
pazyTable = joinpath(root,"nonlinear_wing_propeller","cases","data","pazy_windmilling_trim.csv")
bohnischTable = joinpath(root,"wing_propeller_aeroelastic","cases","data","bohnisch_tractor_trim.csv")
outputFile = joinpath(@__DIR__,"output","windmilling_trim.png")

column(data,header,name) = Float64.(data[:,findfirst(==(name),vec(header))])

data,header = readdlm(pazyTable,',';header=true)
J = column(data,header,"advance_ratio")
beta75 = column(data,header,"beta75_deg")
helix = column(data,header,"helix_angle_75_deg")

bohnisch,bohnischHeader = readdlm(bohnischTable,',';header=true)
windmilling = bohnisch[:,findfirst(==("condition"),vec(bohnischHeader))] .== "windmilling"
bohnischJ = column(bohnisch,bohnischHeader,"advance_ratio")[windmilling]
bohnischBeta = column(bohnisch,bohnischHeader,"beta75_deg")[windmilling]

interpolate(x) = (i = clamp(searchsortedlast(J,x),1,length(J) - 1);
    beta75[i] + (beta75[i + 1] - beta75[i]) * (x - J[i]) / (J[i + 1] - J[i]))
advance(V) = V / (rpm / 60 * 2radius)
pointsJ = advance.(speeds)
pointsBeta = interpolate.(pointsJ)
referenceJ = advance(referenceSpeed)
referenceBeta = interpolate(referenceJ)

blue,orange,gray,ink = colorant"#257de0",colorant"#f47230",colorant"#666666",colorant"#191919"
plt = plot(; size=(900,560),dpi=150,legend=:bottomright,framestyle=:axes,grid=:y,
    gridalpha=0.15,foreground_color_legend=nothing,fontfamily="Helvetica",
    xlabel="Advance ratio J = V/(nD)",ylabel="Blade angle at 0.75R, β75 (deg)",
    xlims=(0.5,5.2),ylims=(10,70),left_margin=4Plots.mm,bottom_margin=4Plots.mm)
plot!(plt,J,helix; color=gray,linestyle=:dash,linewidth=1.5,label="Helix angle φ75 = atan(J/(0.75π))")
plot!(plt,J,beta75; color=blue,linewidth=2,marker=:circle,markersize=4,markerstrokewidth=0,
    label="Pazy rotor, zero mean torque (UVLM trim table)")
scatter!(plt,bohnischJ,bohnischBeta; color=orange,marker=:square,markersize=4.5,markerstrokewidth=0,
    label="Bohnisch case, full scale, 2,500 rpm (100–150 m/s)")
scatter!(plt,pointsJ,pointsBeta; color=:white,markerstrokecolor=blue,markerstrokewidth=1.5,
    marker=:circle,markersize=6,label="Pazy case at 8,000 rpm, 20–80 m/s")
for (V,x,y) in zip(speeds,pointsJ,pointsBeta)
    annotate!(plt,x + 0.06,y - 2.2,text(@sprintf("%.0f m/s",V),8,gray,:left))
end
hline!(plt,[referenceBeta]; color=ink,linestyle=:dot,linewidth=1,label=nothing)
annotate!(plt,0.55,referenceBeta + 1.6,text(@sprintf("constant pitch: β75 = %.2f° (J = %.3f at %.0f m/s, %.0f rpm)",
    referenceBeta,referenceJ,referenceSpeed,rpm),8,ink,:left))
mkpath(dirname(outputFile))
savefig(plt,outputFile)
println("Wrote ",outputFile)
