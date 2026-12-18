# Retained wing-wake length of the Pazy case: steady lift of the rigid Pazy wing
# (UVLM only, no rotor) against the number of wake chords kept.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/validation/check_wing_wake_length.jl
#
# The unsteady UVLM drops the oldest wake row and has no semi-infinite trailing
# vortices, so the trailing legs end, and a transverse vortex of the opposite sign
# remains, one wake length behind the wing. In steady flow the loads then depend on
# that length L only, not on the time step. The reference is the steady lattice with
# semi-infinite trailing vortices (L -> infinity).

using WingPropellerUVLM
using Printf
import AeroBeams as AB

# Parameters
angleOfAttack = 3.0 # deg
freestreamSpeed = 40.0 # m/s
airDensity = 1.225 # kg/m^3
spanwisePanels = 16 # Case lattice (cases/pazy_case.jl)
chordwisePanels = 4
stepsPerChord = 4 # Wake row length = chord/4; the steady loads do not depend on it.
wakeChords = [1.25,2.43,5.0,10.0,20.0,40.0] # Retained wake lengths; 2.43 is the case value.
settlingChords = 12.0 # Chord passages simulated beyond the retained wake length.
outputFile = joinpath(@__DIR__,"..","output","check_wing_wake_length.csv")

_,span,chord,_,_ = AB.geometrical_properties_Pazy(; mesh=:nominal,Λ=0.0,useAePW3Matrices=false)
grid,ratios = wing_to_grid([0.0,0.0],[0.0,span],[0.0,0.0],[chord,chord],[0.0,0.0],[0.0,0.0],
    spanwisePanels,chordwisePanels; spacing_s=Uniform(),spacing_c=Uniform())
_,panelRatios,surface = grid_to_surface_panels(grid; ratios) # The unsteady march takes panels.
# Symmetric: the image across the root is the tunnel wall, as in the case.
# Both halves load the reference area of one half: only ratios of CL are used.
reference = Reference(span * chord,chord,span,zeros(3),freestreamSpeed,airDensity)
freestream = Freestream(freestreamSpeed,deg2rad(angleOfAttack),0.0,zeros(3))
coreSize(c,Δs) = 1e-3 * chord

# Steady reference: semi-infinite trailing vortices
steady = steady_analysis([grid],reference,freestream; symmetric=[true],fcore=coreSize)
CF,_ = body_forces(steady; frame=Wind())
steadyCL = CF[3]
println(@sprintf("Pazy wing %.4f m x %.4f m, alpha %.1f deg, %d x %d panels, wall image",span,chord,
    angleOfAttack,spanwisePanels,chordwisePanels))
println(@sprintf("Semi-infinite wake (steady lattice): CL = %.5f",steadyCL))

rows = Any[["wake_chords","wake_rows","CL","CL_over_semi_infinite"]]
dt = chord / freestreamSpeed / stepsPerChord
for L in wakeChords
    nwake = max(1,round(Int,L * stepsPerChord))
    steps = nwake + round(Int,settlingChords * stepsPerChord)
    # Free-wake marching as examples/rectangular_wing_free_wake.jl, with the wall image.
    system = System([grid]; nw=[nwake])
    system.ratios[1] .= panelRatios
    system.surfaces[1] .= surface
    system.previous_surfaces[1] .= surface
    system.symmetric .= true
    system.surface_id .= 1
    system.wake_finite_core .= true
    system.trailing_vortices .= false
    system.reference[] = reference
    system.freestream[] = freestream
    system.Γ .= 0
    repeatedPoints = repeated_trailing_edge_points(system.surfaces)
    activeWakeRows = [0]
    for step = 1:steps
        copy_surfaces_to_previous!(system,1)
        advance_uvlm_trial!(system,snapshot_uvlm(system),freestream,dt; repeatedPoints,activeWakeRows,η=0.1,
            calculateInfluenceMatrix=true,nearFieldAnalysis=true,derivatives=false)
        commit_wake_rows!(activeWakeRows,[nwake])
        system.nwake .= activeWakeRows
    end
    CFu,_ = body_forces(system; frame=Wind())
    push!(rows,[L,nwake,CFu[3],CFu[3] / steadyCL])
    println(@sprintf("Wake %5.2f chords (%3d rows): CL = %.5f, %.2f %% of the semi-infinite value",L,nwake,
        CFu[3],100CFu[3] / steadyCL))
end
push!(rows,[Inf,0,steadyCL,1.0])
mkpath(dirname(outputFile))
open(outputFile,"w") do io
    for r in rows
        println(io,join(r,","))
    end
end
println("Wrote ",outputFile)
