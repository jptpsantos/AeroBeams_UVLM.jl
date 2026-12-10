# Pazy wing with AeroBeams beam + UVLM (pazy_aerobeams_coupled): static and dynamic responses.
# Run from the repository root:
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/test/regression/pazy.jl [--generate]

include(joinpath(@__DIR__,"regression_data.jl"))
pazyDirectory = joinpath(@__DIR__,"..","..","examples","pazy_aerobeams_coupled")
include(joinpath(pazyDirectory,"PazyWingUVLMStatic.jl"))
include(joinpath(pazyDirectory,"PazyWingUVLMCoupling.jl"))

# Static: same small mesh as test/test_static_uvlm.jl, at 3 deg and 15 m/s
static = run_pazy_wing_uvlm_static(; airspeed=15.0,density=1.225,angle_of_attack=deg2rad(3.0),
    chordwise_panels=2,spanwise_panels=3,symmetric_wing=true,maximum_wake_rows=6,
    core_radius=1e-3,wake_shedding_fraction=0.1,aerodynamic_interaction=true,
    maximum_aerodynamic_time=0.3,minimum_aerodynamic_time=0.02,
    aerodynamic_window_time=0.01,aerodynamic_force_tolerance=1e-4,
    aerodynamic_circulation_tolerance=1e-4,maximum_static_iterations=60,
    static_relaxation=0.5,geometry_tolerance=1e-5,load_tolerance=1e-4,
    consecutive_equilibrium_iterations=2,newton_maximum_iterations=50,
    newton_absolute_tolerance=1e-8,newton_relative_tolerance=1e-8,
    newton_display_iterations=false,progress_frequency=1000)
static.converged || error("Pazy static regression run did not converge")
check_regression_data("pazy_static",(
    "tip_displacement_A" => static.tip_displacement_A,
    "tip_twist_degrees" => static.tip_twist_degrees,
    "applied_nodal_loads" => static.applied_nodal_loads))

# Dynamic: same startup ramp and tip pulse as the "--dynamic" check of test/test_coupling.jl
dynamic = solve!(create_PazyUVLMProblem(;
    airspeed=40.0,density=1.225,angle_of_attack=deg2rad(3.0),sideslip=0.0,
    initial_airspeed_fraction=0.05,airspeed_ramp_duration=0.01,
    duration=0.06,settling_time=0.04,
    chordwise_panels=4,spanwise_panels=15,symmetric_wing=true,
    maximum_wake_rows=80,core_radius=1e-3,wake_shedding_fraction=0.1,
    aerodynamic_interaction=true,save_uvlm_history=false,uvlm_save_frequency=1,
    newton_maximum_iterations=50,newton_absolute_tolerance=1e-8,
    newton_relative_tolerance=1e-8,newton_display_iterations=false,
    newton_always_update_jacobian=false,perturbation_amplitude=0.05,
    perturbation_duration=0.01,animation_frames=7,progress_frequency=100)).results
dynamic.aerodynamic_problem.results.completed || error("Pazy dynamic regression run did not complete")
check_regression_data("pazy_dynamic",(
    "time" => dynamic.time,
    "tip_out_of_plane" => dynamic.tip_out_of_plane,
    "tip_twist_degrees" => dynamic.tip_twist_degrees))
