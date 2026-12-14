# Powered trim for the isolated rigid Chang propeller.
# RPM is varied until the selected near-field model reaches a target thrust.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_thrusting_trim.jl
#
# A parameter left as nothing takes the value of chang_case.jl.

import Pkg
const EXAMPLE_DIR = normpath(joinpath(@__DIR__,".."))
const CASE_DIR = normpath(joinpath(EXAMPLE_DIR,"..","..","examples","chang_linear_aeroelastic"))
Pkg.activate(normpath(joinpath(EXAMPLE_DIR,"..","..")))

using DelimitedFiles
using Printf
using WingPropellerUVLM

include(joinpath(CASE_DIR,"src","ChangAeroelastic.jl"))
using .ChangAeroelastic: load_chang_configuration
config = load_chang_configuration()
include(joinpath(CASE_DIR,"src","chang_propeller_trim.jl"))

# Required powered operating condition
targetThrust = 650.0 # N

# Flow condition
flowSpeed = nothing # m/s; nothing: the case-file trim speed
airDensity = 1.225 # kg/m^3
angleOfAttack = nothing # deg
sideslip = nothing # deg

# Propeller discretization and blade angle
radialPanels = nothing
chordwisePanels = nothing
collectivePitchOffset = 0.0 # deg; zero keeps the Chang twist distribution

# Time stepping and wake
azimuthStep = nothing # deg
simulatedRevolutions = 4
averagedRevolutions = 1
retainedWakeRevolutions = 3
wakeRelaxation = 0.1

# Finite core: a radius in m, or nothing for the span/chord fractions below
coreRadius = config.aerodynamic.core_radius_m
coreSpanFraction = 0.5
coreChordFraction = 0.3
nearFieldForceModel = nothing

# RPM search (nothing: case-file RPM; bracket as fractions of it)
initialRPM = nothing
rpmBracketFactors = (0.85,1.50)
torqueTolerance = 0.25 # N m
thrustTolerance = 1.0 # N
rpmTolerance = 0.25
maximumIterations = 8

outputDirectory = joinpath(EXAMPLE_DIR,"output","chang_thrusting_trim")

target_thrust_n = targetThrust
caseRPM = config.propeller.rotation_rpm
options = ChangWindmillingTrimOptions(
    flow_speed_mps=something(flowSpeed,config.propeller.trim_speed_mps),
    air_density_kgpm3=airDensity,
    angle_of_attack_deg=something(angleOfAttack,config.simulation.angle_of_attack_deg),
    sideslip_deg=something(sideslip,config.simulation.sideslip_deg),
    propeller_radius_m=config.propeller.radius_m,
    propeller_chord_m=config.propeller.chord_m,
    blade_count=config.propeller.blades,
    radial_panels=something(radialPanels,config.propeller.radial_panels),
    chordwise_panels=something(chordwisePanels,config.propeller.chordwise_panels),
    collective_pitch_offset_deg=collectivePitchOffset,
    azimuth_step_deg=something(azimuthStep,config.simulation.azimuth_step_deg),
    simulated_revolutions=simulatedRevolutions,
    averaged_revolutions=averagedRevolutions,
    retained_wake_revolutions=retainedWakeRevolutions,
    wake_relaxation=wakeRelaxation,
    core_radius_m=coreRadius,
    vortex_core_span_fraction=coreSpanFraction,
    vortex_core_chord_fraction=coreChordFraction,
    near_field_force_model=something(nearFieldForceModel,config.simulation.near_field_force_model),
    initial_rpm=something(initialRPM,caseRPM),
    rpm_bracket=rpmBracketFactors .* caseRPM,
    torque_tolerance_nm=torqueTolerance,
    thrust_tolerance_n=thrustTolerance,
    rpm_tolerance=rpmTolerance,
    maximum_root_iterations=maximumIterations
)

println("Chang powered thrust trim")
@printf(
    "  target T=%+.3f N, V=%.3f m/s, alpha=%.3f deg, Chang beta75=%.3f deg\n",
    target_thrust_n,
    options.flow_speed_mps,
    options.angle_of_attack_deg,
    chang_blade_angle_75_deg(options),
)
@printf(
    "  grid=%dx%d, azimuth step=%.3f deg\n",
    options.radial_panels,
    options.chordwise_panels,
    options.azimuth_step_deg,
)
println("  near-field model: $(options.near_field_force_model)")
println("  finite-core radius: $(chang_trim_core_description(options))")

trim_solution = trim_chang_thrusting_rpm(
    options;
    target_thrust_n=target_thrust_n
)
trim = trim_solution.trim
model_label = string(options.near_field_force_model)

output_directory = normpath(outputDirectory)
mkpath(output_directory)

evaluation_path = joinpath(
    output_directory,
    "$(model_label)_thrusting_rpm_evaluations.csv"
)
evaluation_rows = [
    permutedims([
        result.rpm,
        result.mean_thrust_n,
        result.mean_thrust_n - target_thrust_n,
        result.mean_torque_nm,
        result.thrust_coefficient,
        result.torque_coefficient,
        result.advance_ratio,
        result.inflow_ratio,
        result.periodic_thrust_change_n,
        result.periodic_torque_change_nm,
        result.thrust_standard_deviation_n,
        result.torque_standard_deviation_nm
    ])
    for result in trim_solution.evaluations
]
evaluation_matrix = reduce(vcat,evaluation_rows)
open(evaluation_path,"w") do io
    println(
        io,
        "rpm,mean_thrust_n,thrust_residual_n,mean_torque_nm,CT,CQ,J,mu," *
        "last_revolution_thrust_change_n,last_revolution_torque_change_nm," *
        "thrust_std_n,torque_std_nm"
    )
    writedlm(io,evaluation_matrix,',')
end

history_path = joinpath(output_directory,"$(model_label)_thrusting_trim_history.csv")
azimuth_degrees = (
    collect(1:length(trim.torque_history_nm)) .* options.azimuth_step_deg
) .% 360
open(history_path,"w") do io
    println(io,"step,azimuth_deg,torque_nm,thrust_n")
    writedlm(
        io,
        hcat(
            collect(1:length(trim.torque_history_nm)),
            azimuth_degrees,
            trim.torque_history_nm,
            trim.thrust_history_n
        ),
        ','
    )
end

summary_path = joinpath(output_directory,"$(model_label)_thrusting_trim_summary.txt")
open(summary_path,"w") do io
    println(io,"Chang isolated-propeller powered thrust trim")
    println(io,"Near-field force model: $(options.near_field_force_model)")
    println(io,"Finite-core radius: $(chang_trim_core_description(options))")
    @printf(io,"Target mean thrust: %+.10f N\n",target_thrust_n)
    @printf(io,"Flow speed: %.8f m/s\n",options.flow_speed_mps)
    @printf(io,"Air density: %.8f kg/m^3\n",options.air_density_kgpm3)
    @printf(io,"Angle of attack: %.8f deg\n",options.angle_of_attack_deg)
    @printf(io,"Chang blade angle at 75%% radius: %.8f deg\n",chang_blade_angle_75_deg(options))
    @printf(io,"Collective pitch offset: %+.8f deg\n",options.collective_pitch_offset_deg)
    @printf(io,"Grid: %d radial x %d chordwise panels per blade\n",options.radial_panels,options.chordwise_panels)
    @printf(io,"Azimuth step: %.8f deg\n",options.azimuth_step_deg)
    @printf(io,"Simulated/averaged/retained-wake revolutions: %d/%d/%d\n",
        options.simulated_revolutions,options.averaged_revolutions,options.retained_wake_revolutions)
    @printf(io,"Initial RPM: %.8f\n",trim_solution.initial.rpm)
    @printf(io,"Initial mean thrust: %+.10f N\n",trim_solution.initial.mean_thrust_n)
    @printf(io,"Trim RPM: %.8f\n",trim.rpm)
    @printf(io,"Mean thrust: %+.10f N\n",trim.mean_thrust_n)
    @printf(io,"Residual thrust: %+.10f N\n",trim_solution.residual_thrust_n)
    @printf(io,"Aerodynamic shaft torque: %+.10f N m\n",trim.mean_torque_nm)
    @printf(io,"Advance ratio J: %.10f\n",trim.advance_ratio)
    @printf(io,"Inflow ratio mu=J/pi: %.10f\n",trim.inflow_ratio)
    @printf(io,"CT: %+.12e\n",trim.thrust_coefficient)
    @printf(io,"CQ: %+.12e\n",trim.torque_coefficient)
    @printf(io,"Last-revolution thrust standard deviation: %.10f N\n",trim.thrust_standard_deviation_n)
    @printf(io,"Last-revolution torque standard deviation: %.10f N m\n",trim.torque_standard_deviation_nm)
    @printf(io,"Last two revolution mean-thrust change: %+.10f N\n",trim.periodic_thrust_change_n)
    @printf(io,"Last two revolution mean-torque change: %+.10f N m\n",trim.periodic_torque_change_nm)
    println(io,"Mean thrust by revolution (N): $(trim.revolution_mean_thrust_n)")
    println(io,"Mean torque by revolution (N m): $(trim.revolution_mean_torque_nm)")
end

println("\nTrim result")
@printf("  target thrust:  %+.6f N\n",target_thrust_n)
@printf("  trim RPM:       %.4f\n",trim.rpm)
@printf("  mean thrust:    %+.6f N\n",trim.mean_thrust_n)
@printf("  residual:       %+.6f N\n",trim_solution.residual_thrust_n)
@printf("  aerodynamic Q:  %+.6f N m\n",trim.mean_torque_nm)
@printf("  J:              %.8f\n",trim.advance_ratio)
println("  summary:        $summary_path")
println("  evaluations:    $evaluation_path")
println("  trim history:   $history_path")
