# Operating points of the windmilling Pazy rotor (Bohnisch-type blade, case
# examples/nonlinear_wing_propeller, model :pazy) for the constant-rpm and the
# constant-pitch operation, next to the rotors of Mair, Chang, Xu and Bohnisch.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy_propeller/run_operating_points.jl
#
# The zero-torque blade angle comes from the trim table of the case
# (cases/data/pazy_windmilling_trim.csv, run_windmilling_trim.jl). README.md, part 6.

include(joinpath(@__DIR__,"..","..","examples","nonlinear_wing_propeller","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
using DelimitedFiles,Printf

# Parameters
rpmOptions = [6000.0,8000.0,10000.0] # Constant-rpm candidates
speeds = [20.0,30.0,40.0,50.0,60.0,70.0,80.0] # m/s
referenceRpm = 8000.0 # Constant pitch: blade angle of zero torque at referenceRpm and referenceSpeed
referenceSpeed = 40.0 # m/s
wingFirstMode = 4.19 # Hz, Pazy first bending with the nacelle (output/pazy_frequencies_with_nacelle.csv)
mountFrequencies = [10.0,39.9] # Hz: whirl-tuned design of this study, and the Xu-scaled case mount
soundSpeed = 340.3 # m/s
kinematicViscosity = 1.46e-5 # m^2/s
outputDirectory = joinpath(@__DIR__,"output")

# Rotors of the references. Mair et al. (Nonlinear Dyn. 104, 2021, Table 1: basic
# model after Reed); Chang et al. (VFS Forum 80, 2024: wing_propeller_aeroelastic/cases/
# chang_case.jl); Xu (TU Delft thesis 2020, Tables 9.3-9.4: xu_case.jl); Bohnisch et al.
# (bohnisch_case.jl, trim table at 130 m/s). Mair's blade count is not legible in our
# copy of Table 1; Chang's rotor has the same c/R.
references = [
    (; name="Mair (Reed basic model)",R=0.152,blades=missing,chord=0.026,rpm=40 * 30 / pi,V=6.7,mount=sqrt(0.4 / 1.78e-4) / 2pi,
        operation="fixed rpm and airspeed, helical blade (Houbolt-Reed)"),
    (; name="Chang",R=1.15,blades=4,chord=0.197,rpm=1232.633 * 82 / 65,V=82.0,mount=7.97,
        operation="constant J (1,233 rpm at 65 m/s), linear twist 62.6 to 21.4 deg"),
    (; name="Xu",R=0.762,blades=3,chord=0.094,rpm=30 * 77 / (1.96 * 0.762),V=77.0,mount=7.0,
        operation="constant J = 1.96, constant geometric pitch, beta75 35 deg"),
    (; name="Bohnisch",R=0.9,blades=4,chord=0.27,rpm=2500.0,V=130.0,mount=sqrt(65000 / 4.85) / 2pi,
        operation="constant 2,500 rpm, beta75 trimmed (30.4-41.6 deg at 100-150 m/s)"),
]

mkpath(outputDirectory)
println("Reference rotors")
rows = Any[["rotor","R_m","blades","c_over_R","rpm","V_mps","J","Omega_over_mount","tip_speed_mps","operation"]]
for r in references
    J = r.V / (r.rpm / 60 * 2r.R)
    Ω = r.rpm * pi / 30
    push!(rows,[r.name,r.R,r.blades,r.chord / r.R,r.rpm,r.V,J,Ω / (2pi * r.mount),Ω * r.R,r.operation])
    @printf("%-24s R %.3f m, c/R %.3f, %6.0f rpm at %5.1f m/s: J %.2f, Omega/omega_mount %.2f, tip speed %.0f m/s\n",
        r.name,r.R,r.chord / r.R,r.rpm,r.V,J,Ω / (2pi * r.mount),Ω * r.R)
end
writedlm(joinpath(outputDirectory,"reference_rotors.csv"),rows,',')

# The Pazy rotor of the case and its trim table
configuration = reference_parameters(:pazy)
resolved = resolve_pazy_config(configuration)
propeller,core = resolved.propeller,pazy_rotor_numerics(resolved) # core: rotor numerics of the trim
R,D,c = propeller.radius_m,2propeller.radius_m,propeller.chord_m
table = pazy_windmilling_table(pazy_trim_key(propeller,core))
Jmax = last(table).advance_ratio
println("\nPazy rotor: ",propeller.blades," blades, D = ",D," m, chord ",c," m (c/R ",c / R,"), root ",
    propeller.root_radius_m," m; trim table J = ",first(table).advance_ratio," to ",Jmax)

point(rpm,V,J,β) = begin
    Ω = rpm * pi / 30
    (; rpm,V,J,β,φ=atand(J / (0.75pi)),tip=Ω * R,mach=hypot(V,Ω * R) / soundSpeed,
        re=hypot(V,0.75Ω * R) * c / kinematicViscosity,f1P=rpm / 60,wing=rpm / 60 / wingFirstMode,
        mount=[rpm / 60 / f for f in mountFrequencies])
end
header = ["operation","rpm","V_mps","J","beta75_deg","helix75_deg","alpha75_deg","tip_speed_mps","helical_tip_mach",
    "Re75","rotor_frequency_Hz","Omega_over_wing1",["Omega_over_mount_$(f)Hz" for f in mountFrequencies]...]
rows = Any[header]
print_point(p) = @printf("  %6.0f rpm  V %4.0f  J %5.2f  beta75 %6.2f  (helix %5.2f, %+5.2f)  tip %5.1f m/s  M %.3f  Re75 %6.0f  1P %5.1f Hz  Ω/ω1 %5.1f  Ω/ωm %s\n",
    p.rpm,p.V,p.J,p.β,p.φ,p.β - p.φ,p.tip,p.mach,p.re,p.f1P,p.wing,join((@sprintf("%.1f",x) for x in p.mount)," / "))

# Constant rpm: the blade angle is trimmed at each airspeed
for rpm in rpmOptions
    println("\nConstant rpm, ",rpm," rpm")
    for V in speeds
        J = V / (rpm / 60 * D)
        J > Jmax && (println("  V $V: J = $(round(J; digits=2)) beyond the trim table"); continue)
        p = point(rpm,V,J,windmilling_beta75_deg(propeller,core,J))
        print_point(p)
        push!(rows,["constant_rpm",p.rpm,p.V,p.J,p.β,p.φ,p.β - p.φ,p.tip,p.mach,p.re,p.f1P,p.wing,p.mount...])
    end
end

# Constant pitch: the blade angle of zero torque at the reference point is held
referenceJ = referenceSpeed / (referenceRpm / 60 * D)
β = windmilling_beta75_deg(propeller,core,referenceJ)
Jw = windmilling_advance_ratio(propeller,core,β)
println("\nConstant pitch, beta75 = ",round(β; digits=3)," deg (windmilling J = ",round(Jw; digits=4),")")
for V in speeds
    p = point(60V / (Jw * D),V,Jw,β)
    print_point(p)
    push!(rows,["constant_pitch",p.rpm,p.V,p.J,p.β,p.φ,p.β - p.φ,p.tip,p.mach,p.re,p.f1P,p.wing,p.mount...])
end
writedlm(joinpath(outputDirectory,"pazy_operating_points.csv"),rows,',')
println("\nWrote ",joinpath(outputDirectory,"pazy_operating_points.csv"))
