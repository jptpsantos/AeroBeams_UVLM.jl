# Realistic propeller and nacelle for the Pazy wing: candidates, operating points,
# effect on the Pazy modes and flutter, and mount frequency for a whirl speed in the tunnel.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy_propeller/run_propeller_design.jl
# README.md in this folder discusses the results.

include(joinpath(@__DIR__,"PazyPropellerDesign.jl"))
using DelimitedFiles

# Parameters
tunnelSpeeds = [20.0,42.35,60.0] # m/s: low, design, highest Pazy test speed (58 m/s offset)
hubAheadOfLeadingEdge = 0.045 # m: motor (17 mm), mount and spinner ahead of the leading edge
mountDampingRatio = 0.01 # Flexure mount
whirlTargets = [30.0,40.0,50.0] # m/s: isolated whirl speeds to place the mount for
stationNodes = [5,8,10] # Nominal-mesh nodes (ribs) for the nacelle
flutterSweep = true # Native strip-theory flutter onset with the nacelle (minutes per station)
outputDirectory = joinpath(@__DIR__,"output")

pazy = pazy_geometry()
xHub = -(pazy.eaFromLE + hubAheadOfLeadingEdge) # From the elastic axis, + downstream

# Rotors: 3 blades (an isotropic rotor; two-blade rotors make the whirl problem periodic).
spin(m,R) = blade_set_spin_inertia(m,R)
rotors = [
    rotor(; name="Xu scaled (current)",diameter_m=2 * 0.0735264,blades=3,chord_over_radius=0.094 / 0.762,
        pitch_over_diameter=1.96,mass_kg=NaN,spin_inertia_kgm2=NaN,root_fraction=0.125 / 0.762),
    rotor(; name="5 in, P/D 1.0",diameter_m=5 * 0.0254,blades=3,chord_over_radius=0.17,
        pitch_over_diameter=1.0,mass_kg=0.0035,spin_inertia_kgm2=spin(0.0035,2.5 * 0.0254)),
    rotor(; name="6 in, P/D 1.0",diameter_m=6 * 0.0254,blades=3,chord_over_radius=0.17,
        pitch_over_diameter=1.0,mass_kg=0.0055,spin_inertia_kgm2=spin(0.0055,3 * 0.0254)),
    rotor(; name="6 in, P/D 1.3",diameter_m=6 * 0.0254,blades=3,chord_over_radius=0.17,
        pitch_over_diameter=1.3,mass_kg=0.0055,spin_inertia_kgm2=spin(0.0055,3 * 0.0254)),
    rotor(; name="7 in, P/D 1.0",diameter_m=7 * 0.0254,blades=3,chord_over_radius=0.17,
        pitch_over_diameter=1.0,mass_kg=0.0085,spin_inertia_kgm2=spin(0.0085,3.5 * 0.0254)),
]

# Nacelles: point components (PazyPropellerDesign.jl), hub at xHub
powered_nacelle(r) = powered_nacelle(r,xHub,pazy.eaFromLE)
windmilling_nacelle(r) = windmilling_nacelle(r,xHub,pazy.eaFromLE)
xuScaled = XU_SCALED_NACELLE

mkpath(outputDirectory)
wingMass = sum(e.sectional.I[1,1] * e.geometry.Δℓ for b in pazy_with_nacelle(nothing,0).beams for e in b.elements)
println("Pazy distributed beam mass (tip-rod point inertias excluded): $(round(1000wingMass; digits=1)) g")
println("Pazy: semispan $(round(pazy.span; digits=4)) m, chord $(round(pazy.chord; digits=4)) m, ",
    "elastic axis $(round(1000pazy.eaFromLE; digits=1)) mm aft of the leading edge; hub at x = $(round(1000xHub; digits=1)) mm")

# 1. Rotors at the tunnel speeds (windmilling, J = P/D)
println("\n1. Windmilling rotors")
rows = Any[["rotor","D_m","chord_m","solidity","beta75_deg","V_mps","rpm","rpm_limit_margin","tip_mach","Re75"]]
for r in rotors, V in tunnelSpeeds
    o = operating_point(r,V)
    push!(rows,[r.name,r.diameter_m,r.chord_m,r.solidity,r.beta75_deg,V,o.rpm,o.rpm_margin,o.tip_mach,o.reynolds75])
    @printf("%-20s V=%5.1f  rpm=%6.0f (limit margin %.2f)  tip Mach %.2f  Re75 %.2e  beta75 %.1f°  sigma %.3f\n",
        r.name,V,o.rpm,o.rpm_margin,o.tip_mach,o.reynolds75,r.beta75_deg,r.solidity)
end
writedlm(joinpath(outputDirectory,"rotor_operating_points.csv"),permutedims(hcat(rows...)),',')

# 2. Nacelles
println("\n2. Nacelles (pivot on the elastic axis)")
nacelles = Dict{String,Any}("Xu scaled (current)" => xuScaled)
for r in rotors[2:end]
    nacelles[r.name] = powered_nacelle(r)
end
nacelles["6 in, P/D 1.0, unpowered"] = windmilling_nacelle(rotors[3])
for (name,n) in sort(collect(nacelles); by=first)
    @printf("%-26s m = %5.1f g  S = %8.2e kg m  x_cg = %6.1f mm  I_P = %8.2e  I_cm = %8.2e  Ix = %8.2e kg m²\n",
        name,1000n.mass_kg,n.first_moment_kgm,1000n.centre_of_mass_x,n.pitch_yaw_inertia_kgm2,
        n.centre_inertia_kgm2,n.spin_inertia_kgm2)
end

# 3. Isolated whirl flutter (rigid wing): speed at the Xu-scaled mount frequency, and
# the mount frequency that places whirl at each target speed
println("\n3. Isolated whirl flutter (rigid wing, Houbolt–Reed derivatives, ζ = $mountDampingRatio)")
pairs = Any[(rotors[1],xuScaled,"Xu scaled (current)",-0.1119298)]
append!(pairs,[(r,nacelles[r.name],r.name,xHub) for r in rotors[2:end]])
push!(pairs,(rotors[3],nacelles["6 in, P/D 1.0, unpowered"],"6 in, P/D 1.0, unpowered",xHub))
rows = Any[vcat(["configuration","whirl_speed_at_39.9Hz_mps"],["mount_Hz_for_$(Int(v))_mps" for v in whirlTargets])]
for (r,n,name,e) in pairs
    w = whirl_flutter_speed(r,n,39.9; damping_ratio=mountDampingRatio,hub_from_pivot=e)
    f = [mount_frequency_for_whirl(r,n,v; damping_ratio=mountDampingRatio,hub_from_pivot=e) for v in whirlTargets]
    push!(rows,vcat([name,w.speed],f))
    @printf("%-26s whirl at 39.9 Hz mount: %6.1f m/s (%5.1f Hz);  mount for %s m/s: %s Hz\n",name,w.speed,w.frequency,
        join(Int.(whirlTargets),"/"),join([@sprintf("%.1f",x) for x in f],"/"))
end
writedlm(joinpath(outputDirectory,"isolated_whirl.csv"),permutedims(hcat(rows...)),',')

# 4. Pazy modes with the non-rotating nacelle (rigid mount) at the stations
println("\n4. Pazy in-vacuo frequencies [Hz] with the nacelle (tip rod on)")
selected = nacelles["6 in, P/D 1.0"]
rows = Any[["configuration","station_y_m","f1","f2","f3","f4","f5","f6"]]
f = pazy_frequencies(nothing,0)
push!(rows,vcat(["clean",NaN],f))
@printf("%-34s %s\n","clean",join([@sprintf("%7.2f",x) for x in f]," "))
for (name,n) in (("6 in, P/D 1.0",selected),("Xu scaled (current)",xuScaled)), node in stationNodes
    y = pazy.stations[node]
    r = name == "Xu scaled (current)" ? rotors[1] : rotors[3]
    clearance = (y - r.R,pazy.span - y - r.R)
    fNacelle = pazy_frequencies(n,node)
    push!(rows,vcat(["$name at node $node",y],fNacelle))
    @printf("%-22s node %2d y=%.3f (disk %.3f/%.3f m from root/tip) %s\n",name,node,y,clearance...,
        join([@sprintf("%7.2f",x) for x in fNacelle]," "))
end
writedlm(joinpath(outputDirectory,"pazy_frequencies_with_nacelle.csv"),permutedims(hcat(rows...)),',')

# 5. Pazy flutter onset (native strip theory, root pitch 3°) with the nacelle mass
if flutterSweep
    println("\n5. Pazy flutter onset (strip theory, 3°), nacelle as a point inertia, no rotor aerodynamics")
    rows = Any[["configuration","onset_mps","frequency_Hz"]]
    o = pazy_flutter_onset(nothing,0)
    push!(rows,["clean",o.speed,o.frequency])
    @printf("%-34s %5.0f m/s  %5.1f Hz\n","clean",o.speed,o.frequency)
    for node in stationNodes
        onset = pazy_flutter_onset(selected,node)
        push!(rows,["6 in, P/D 1.0 at node $node",onset.speed,onset.frequency])
        @printf("%-34s %5.0f m/s  %5.1f Hz\n","6 in, P/D 1.0 at node $node",onset.speed,onset.frequency)
    end
    writedlm(joinpath(outputDirectory,"pazy_flutter_with_nacelle.csv"),permutedims(hcat(rows...)),',')
end
