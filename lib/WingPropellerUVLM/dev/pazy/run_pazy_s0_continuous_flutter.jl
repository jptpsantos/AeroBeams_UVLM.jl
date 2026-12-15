# Rectangular (S0) Pazy wing: one UVLM integration through both speed sweeps.
# From the repository root:
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_s0_continuous_flutter.jl
# Set smoke = true for a short execution check, which cannot identify flutter.
println("Loading the coupled UVLM solver...")
flush(stdout)
# Establish the examples dependency graph before the plotting helpers load.
include(joinpath(@__DIR__,"..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMCoupling.jl"))
include(joinpath(@__DIR__,"PazyContinuousLCOSweep.jl"))
using Dates
BLAS.set_num_threads(1)

# Native AeroBeams rectangular wing and flexible wingtip rod.
mesh = :refined
sweepAngle = 0.0
beamWingtipRod = true
nElementsWingtipRod = 16
angle_of_attack = deg2rad(3.0)        # fixed freestream incidence [rad]

# Both ramps have the same rate. Increase durations to check sweep-rate effects.
initial_speed = 35.0                 # m/s, below the expected hump region
peak_speed = 75.0                    # m/s, above the expected hump region
upsweep_duration = 80.0              # s: 35 -> 75 at +0.5 m/s^2
downsweep_duration = 80.0            # s: 75 -> 35 at -0.5 m/s^2
chordwise_panels = 10
spanwise_panels = 20
time_step_chords = 0.25              # fixed dt sized at peak_speed
wake_length_chords = 5.0
core_radius = 1e-6                   # m, same as run_pazy_wing_uvlm.jl
perturbation_amplitude = 0.01        # N, small initial tip pulse to seed motion
perturbation_duration = 0.1          # s; no additional pulse at reversal
smoke = false                        # true: short execution check; cannot identify flutter

if smoke
    # Keep the physical model and UVLM mesh; only shorten the speed excursion.
    peak_speed = 35.01
    upsweep_duration = 0.01
    downsweep_duration = 0.01
    perturbation_duration = 0.002
end

# A new directory per execution preserves previous runs.
runLabel = (smoke ? "smoke_" : "run_") * Dates.format(now(),"yyyymmdd_HHMMSS_sss")
output_directory = joinpath(@__DIR__,"output","S0_continuous_flutter","AoA3",runLabel)
println("Rectangular Pazy wing at 3 deg: $initial_speed -> $peak_speed -> $initial_speed m/s")
println("Simulated duration: $(upsweep_duration + downsweep_duration) s")
println("Outputs: $output_directory")
flush(stdout)

continuous_flutter_results = run_pazy_continuous_LCO(;
    initial_speed,peak_speed,upsweep_duration,downsweep_duration,
    density=1.225,angle_of_attack,mesh,sweepAngle,
    useAePW3Matrices=false,withWingtipRod=true,beamWingtipRod,nElementsWingtipRod,
    tipMassConfig=:baseline,tipRodInertiaCorrection=false,
    chordwise_panels,spanwise_panels,time_step_chords,wake_length_chords,
    core_radius,perturbation_amplitude,perturbation_duration,
    newton_maximum_iterations=100,
    coupling_scheme=:strong,coupling_maximum_iterations=300,
    coupling_relaxation=0.5,coupling_geometry_tolerance=1e-4,
    coupling_load_tolerance=1e-4,progress_frequency=100,
    output_directory)

# Scalar histories are available for analysis in the IDE:
# continuous_flutter_results.upsweep / .downsweep:
#   time, airspeed_history, root_strain_ue, tip_out_of_plane, tip_twist_degrees
# CSVs and strain plots are saved automatically. Transition speeds must be
# assessed from sustained oscillations and confirmed using slower sweeps/holds.
if smoke
    @assert continuous_flutter_results.result.pazy_parameters.mesh == :refined
    @assert continuous_flutter_results.result.pazy_parameters.beamWingtipRod
    @assert continuous_flutter_results.result.pazy_parameters.sweepAngle == 0.0
    @assert all(isfinite,continuous_flutter_results.result.tip_out_of_plane)
    @assert continuous_flutter_results.upsweep.tip_out_of_plane ==
        continuous_flutter_results.result.tip_out_of_plane[continuous_flutter_results.upsweep.indices]
    @assert continuous_flutter_results.downsweep.tip_out_of_plane ==
        continuous_flutter_results.result.tip_out_of_plane[continuous_flutter_results.downsweep.indices]
    @assert last(continuous_flutter_results.upsweep.airspeed_history) == peak_speed
    @assert last(continuous_flutter_results.downsweep.airspeed_history) == initial_speed
    println("Smoke check passed; this short run is not a flutter prediction.")
end
