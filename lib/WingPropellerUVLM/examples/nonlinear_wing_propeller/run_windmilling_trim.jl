# Windmilling trim table of a Pazy rotor (propeller.design = :bohnisch_blade or
# :practical_blade): the blade angle at 0.75R that gives zero mean shaft torque at each
# advance ratio J = V/(nD), for the isolated rotor in the free-wake UVLM
# (src/windmilling_trim.jl). The Pazy case interpolates it for the :constant_rpm and
# :constant_pitch operations (src/PazyRotor.jl). Run it again after changing the
# blades, chord, root radius, pitch (P/D), blade panels, core radius, azimuth step or
# retained rotor wake of cases/pazy_case.jl.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/run_windmilling_trim.jl
#
# In the inviscid, incompressible UVLM the trim depends on J and on the blade shape
# only, so one table serves every rpm and airspeed. The rotor keeps the case
# discretization (blade panels, core radius, azimuth step, retained wake) so that the
# trimmed blade angle windmills in the coupled model.
#
# Two exact operating points are added to the table:
#   - the constant-rpm reference, J = V_ref/(n D) at rpm and reference_speed_mps
#     (beta75 trimmed at the held rpm);
#   - :practical_blade, the fixed-pitch blade as built (no collective): the rpm of zero
#     torque at reference_speed_mps (pazy_fixed_pitch_trim), which gives its J0.
# Lengths in metres, angles in degrees.

include(joinpath(@__DIR__,"src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
using DelimitedFiles
using WingPropellerUVLM: given_settings,override_settings
include(joinpath(@__DIR__,"src","windmilling_trim.jl"))

# Parameters (nothing: the value of cases/pazy_case.jl)
propellerDesign = :bohnisch_blade # :bohnisch_blade or :practical_blade
blades = nothing # Number of blades; the case reference is 4 (:bohnisch_blade) or 3 (:practical_blade).
pitchOverDiameter = nothing # :practical_blade: geometric pitch P/D; the case reference is 2.0.
propellerRadialPanels = nothing
propellerChordwisePanels = nothing
coreRadius = nothing # m
rpm = nothing # Any rpm gives the same table; nothing: the case rpm.
referenceSpeed = nothing # m/s: the exact reference points (nothing: 40 m/s).
advanceRatios = [0.75,1.0,1.25,1.5,1.75,2.0,2.5,3.0,3.5,4.0,4.5,5.0] # J = V/(nD)
azimuthStep = nothing # deg
revolutions = 4 # Simulated revolutions; the last one is averaged.
wakeRevolutions = nothing # Retained rotor wake, in revolutions (integer).
torqueTolerance = 1e-6 # |CQ| at trim.
trimFile = PAZY_TRIM_CSV # Rows of the same rotor and J are replaced.

# Rotor of the case. The fixed blade angle only skips the table lookup of the case.
configuration = override_settings(reference_parameters(:pazy);
    propeller=(; design=propellerDesign,operation=:constant_rpm,blades,pitch_over_diameter=pitchOverDiameter,
        radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels,rpm,
        reference_speed_mps=referenceSpeed,beta75_deg=0.0),
    simulation=(; azimuth_step_deg=azimuthStep),
    aerodynamic=(; core_radius_m=coreRadius),
    wake=(; retained_revolutions_propeller=wakeRevolutions))
resolved = resolve_pazy_config(configuration)
propeller = resolved.propeller
numerics = pazy_rotor_numerics(resolved)
key = pazy_trim_key(propeller,numerics)
println("Rotor: ",key,"; rpm ",propeller.rpm)

# Trim at each advance ratio, and at the constant-rpm reference point
D = 2propeller.radius_m
referenceJ = propeller.reference_speed_mps / (propeller.rpm / 60 * D)
trims = Any[]
for J in sort(unique(vcat(advanceRatios,referenceJ)))
    t0 = time()
    trim = pazy_windmilling_trim(propeller,numerics,propeller.rpm,J; tolerance=torqueTolerance,revolutions)
    println("J = $(round(J; digits=5)): beta75 = $(round(trim.beta75; digits=3)) deg (helix ",
        "$(round(trim.helix_angle_75_deg; digits=3))), CT = $(round(trim.CT; sigdigits=4)), ",
        "CQ = $(round(trim.CQ; sigdigits=3)), $(round(time() - t0; digits=0)) s")
    flush(stdout)
    push!(trims,trim)
end
# Fixed pitch: the rpm of zero torque of the practical blade as built
if propeller.design == :practical_blade
    t0 = time()
    β75 = practical_design_beta75_deg(propeller)
    trim = pazy_fixed_pitch_trim(propeller,numerics,β75,propeller.reference_speed_mps; tolerance=torqueTolerance,
        revolutions)
    println("Fixed pitch beta75 = $(round(β75; digits=3)) deg (P/D = $(propeller.pitch_over_diameter)): ",
        "windmills at J0 = $(round(trim.advance_ratio; digits=5)), $(round(trim.rpm; digits=1)) rpm at ",
        "$(propeller.reference_speed_mps) m/s, CQ = $(round(trim.CQ; sigdigits=3)), $(round(time() - t0; digits=0)) s")
    push!(trims,trim)
end
rows = [[key.design,key.blades,key.chord_over_radius,key.root_fraction,key.pitch_over_diameter,key.radial_panels,
    key.chordwise_panels,key.core_over_chord,key.azimuth_step_deg,key.wake_revolutions,t.advance_ratio,t.beta75,
    t.helix_angle_75_deg,t.CT,t.CQ] for t in trims]

# Write: keep the rows of other rotors and advance ratios
header = PAZY_TRIM_HEADER
kept = Any[]
if isfile(trimFile)
    data,fileHeader = readdlm(trimFile,',',Any; header=true)
    vec(String.(fileHeader)) == header || error("$trimFile does not have the columns ",join(header,","))
    for i in axes(data,1)
        same = pazy_trim_row_matches(data,fileHeader,i,key) &&
               any(isapprox(Float64(data[i,11]),r[11]; rtol=1e-9) for r in rows)
        same || push!(kept,data[i,:])
    end
end
allRows = sort(vcat(kept,rows); by=r -> (String(r[1]),Float64.(r[2:11])...))
mkpath(dirname(trimFile))
open(trimFile,"w") do io
    println(io,join(header,","))
    for r in allRows
        println(io,join(r,","))
    end
end
println("Wrote ",trimFile)
