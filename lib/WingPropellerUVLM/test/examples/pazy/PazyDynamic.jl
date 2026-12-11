# Dynamic response of the Pazy wing (AeroBeams beam + UVLM) to a startup airspeed ramp
# and a tip pulse, on a small mesh.
# Needs AeroBeams: run in the examples environment.

@isdefined(create_PazyUVLMProblem) ||
    include(joinpath(@__DIR__,"..","..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMCoupling.jl"))

# Flow condition
airspeed = 40.0 # m/s
airDensity = 1.225 # kg/m^3
angleOfAttack = 3.0 # deg

# UVLM discretization and wake
chordwisePanels = 4
spanwisePanels = 15
maximumWakeRows = 80

# Time
duration = 0.06
settlingTime = 0.04

# Create and solve problem
problem = create_PazyUVLMProblem(; airspeed=airspeed,density=airDensity,angle_of_attack=deg2rad(angleOfAttack),sideslip=0.0,
    initial_airspeed_fraction=0.05,airspeed_ramp_duration=0.01,
    duration=duration,settling_time=settlingTime,
    chordwise_panels=chordwisePanels,spanwise_panels=spanwisePanels,symmetric_wing=true,
    maximum_wake_rows=maximumWakeRows,core_radius=1e-3,wake_shedding_fraction=0.1,
    aerodynamic_interaction=true,save_uvlm_history=false,uvlm_save_frequency=1,
    newton_maximum_iterations=50,newton_absolute_tolerance=1e-8,
    newton_relative_tolerance=1e-8,newton_display_iterations=false,
    newton_always_update_jacobian=false,perturbation_amplitude=0.05,
    perturbation_duration=0.01,animation_frames=7,progress_frequency=100)
solve!(problem)
results = problem.results
results.aerodynamic_problem.results.completed || error("Pazy dynamic test run did not complete")

# Time, tip out-of-plane displacement and tip twist
t = results.time
tipOutOfPlane = results.tip_out_of_plane
tipTwist = results.tip_twist_degrees
