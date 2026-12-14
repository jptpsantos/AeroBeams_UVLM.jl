# Run zero-torque windmilling and thrusting trims for the Chang propeller.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_propeller_trims.jl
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

# Flow condition
flowSpeed = 65.0 # m/s
airDensity = 1.225 # kg/m^3
angleOfAttack = 3.0 # deg
sideslip = nothing # deg

# Propeller discretization and blade angle
radialPanels = 10
chordwisePanels = 10
collectivePitchOffset = 0.0 # deg, added to the Chang twist distribution

# Time stepping and wake
azimuthStep = 2.5 # deg
simulatedRevolutions = 4
averagedRevolutions = 1
retainedWakeRevolutions = 1
wakeRelaxation = 0.1

# Finite core: a radius in m, or nothing for the span/chord fractions below
coreRadius = 0.001
coreSpanFraction = 0.0
coreChordFraction = 0.001
nearFieldForceModel = nothing

# RPM search (nothing: case-file RPM; bracket as fractions of it)
initialRPM = nothing
rpmBracketFactors = (0.85,1.15)
targetThrust = 650.0 # N, thrusting trim
torqueTolerance = 0.25 # N m
thrustTolerance = 1.0 # N
rpmTolerance = 0.25
maximumIterations = 8

outputDirectory = joinpath(EXAMPLE_DIR,"output","chang_propeller_trims")

caseRPM = config.propeller.rotation_rpm
options = ChangWindmillingTrimOptions(
    flow_speed_mps=flowSpeed,
    air_density_kgpm3=airDensity,
    angle_of_attack_deg=angleOfAttack,
    sideslip_deg=something(sideslip,config.simulation.sideslip_deg),
    propeller_radius_m=config.propeller.radius_m,
    propeller_chord_m=config.propeller.chord_m,
    blade_count=config.propeller.blades,
    radial_panels=radialPanels,
    chordwise_panels=chordwisePanels,
    collective_pitch_offset_deg=collectivePitchOffset,
    azimuth_step_deg=azimuthStep,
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

target_thrust_n = targetThrust
output_directory = normpath(outputDirectory)
mkpath(output_directory)

function write_trim_outputs(output_directory,label,solution; target_thrust_n=nothing)
    trim = solution.trim
    evaluation_path = joinpath(output_directory,"$(label)_evaluations.csv")
    evaluation_rows = [
        permutedims([
            result.rpm,
            result.mean_torque_nm,
            result.mean_thrust_n,
            result.torque_coefficient,
            result.thrust_coefficient,
            result.advance_ratio,
            result.inflow_ratio,
            result.periodic_torque_change_nm,
            result.periodic_thrust_change_n,
            result.torque_standard_deviation_nm,
            result.thrust_standard_deviation_n
        ]) for result in solution.evaluations
    ]
    evaluation_matrix = reduce(vcat,evaluation_rows)
    open(evaluation_path,"w") do io
        println(
            io,
            "rpm,mean_torque_nm,mean_thrust_n,CQ,CT,J,mu,"
            * "last_revolution_torque_change_nm,last_revolution_thrust_change_n,"
            * "torque_std_nm,thrust_std_n"
        )
        writedlm(io,evaluation_matrix,',')
    end

    history_path = joinpath(output_directory,"$(label)_history.csv")
    azimuth_degrees = (collect(1:length(trim.torque_history_nm)) .*
                       options.azimuth_step_deg) .% 360
    open(history_path,"w") do io
        println(io,"step,azimuth_deg,torque_nm,thrust_n")
        writedlm(io,
            hcat(
                collect(1:length(trim.torque_history_nm)),
                azimuth_degrees,
                trim.torque_history_nm,
                trim.thrust_history_n
            ),',')
    end

    summary_path = joinpath(output_directory,"$(label)_summary.txt")
    open(summary_path,"w") do io
        println(io,"Chang isolated-propeller trim: $label")
        println(io,"Near-field force model: $(options.near_field_force_model)")
        println(io,"Finite-core radius: $(chang_trim_core_description(options))")
        @printf(io,"Flow speed: %.8f m/s\n",options.flow_speed_mps)
        @printf(io,"Angle of attack: %.8f deg\n",options.angle_of_attack_deg)
        @printf(io,"Blade angle at 75%% radius: %.8f deg\n",chang_blade_angle_75_deg(options))
        @printf(io,"Grid: %d radial x %d chordwise panels per blade\n",
            options.radial_panels,options.chordwise_panels)
        @printf(io,"RPM: %.8f\n",trim.rpm)
        @printf(io,"Mean torque: %+.10f N m\n",trim.mean_torque_nm)
        @printf(io,"Mean thrust: %+.10f N\n",trim.mean_thrust_n)
        if isnothing(target_thrust_n)
            @printf(io,"Torque residual: %+.10f N m\n",trim.mean_torque_nm)
        else
            @printf(io,"Target thrust: %.10f N\n",target_thrust_n)
            @printf(io,"Thrust residual: %+.10f N\n",trim.mean_thrust_n - target_thrust_n)
        end
        @printf(io,"J: %.10f\n",trim.advance_ratio)
        @printf(io,"mu=J/pi: %.10f\n",trim.inflow_ratio)
        @printf(io,"CQ: %+.12e\n",trim.torque_coefficient)
        @printf(io,"CT: %+.12e\n",trim.thrust_coefficient)
    end
    return (; evaluation_path,history_path,summary_path)
end

println("Chang propeller trims")
@printf("  V=%.3f m/s, alpha=%.3f deg, target thrust=%.3f N\n",
    options.flow_speed_mps,options.angle_of_attack_deg,target_thrust_n)
println("  Running windmilling trim (Q=0)...")
windmilling_solution = trim_chang_windmilling_rpm(options)
println("  Running thrusting trim (T=$(target_thrust_n) N)...")
thrusting_solution = trim_chang_thrusting_rpm(
    options;
    target_thrust_n=target_thrust_n
)

windmilling_paths = write_trim_outputs(output_directory,"windmilling",windmilling_solution)
thrusting_paths = write_trim_outputs(
    output_directory,
    "thrusting_$(Int(round(target_thrust_n)))N",
    thrusting_solution;
    target_thrust_n=target_thrust_n
)

summary_path = joinpath(output_directory,"trim_comparison_summary.txt")
open(summary_path,"w") do io
    println(io,"Chang propeller trim comparison")
    @printf(io,"Windmilling: RPM=%.8f, Q=%+.10f N m, T=%+.10f N\n",
        windmilling_solution.trim.rpm,
        windmilling_solution.trim.mean_torque_nm,
        windmilling_solution.trim.mean_thrust_n)
    @printf(io,"Thrusting: target T=%.8f N, RPM=%.8f, Q=%+.10f N m, T=%+.10f N\n",
        target_thrust_n,
        thrusting_solution.trim.rpm,
        thrusting_solution.trim.mean_torque_nm,
        thrusting_solution.trim.mean_thrust_n)
end

println("\nTrim results")
@printf("  windmilling: RPM=%.4f, Q=%+.6f N m, T=%+.6f N\n",
    windmilling_solution.trim.rpm,
    windmilling_solution.trim.mean_torque_nm,
    windmilling_solution.trim.mean_thrust_n)
@printf("  thrusting:   RPM=%.4f, Q=%+.6f N m, T=%+.6f N\n",
    thrusting_solution.trim.rpm,
    thrusting_solution.trim.mean_torque_nm,
    thrusting_solution.trim.mean_thrust_n)
println("  comparison:   $summary_path")
println("  windmilling:  $(windmilling_paths.summary_path)")
println("  thrusting:    $(thrusting_paths.summary_path)")