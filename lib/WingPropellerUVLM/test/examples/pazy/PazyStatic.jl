# Static aeroelastic equilibrium of the Pazy wing (AeroBeams beam + UVLM), on a small mesh.
# Needs AeroBeams: run in the examples environment.

@isdefined(run_pazy_wing_uvlm_static) ||
    include(joinpath(@__DIR__,"..","..","..","examples","pazy_aerobeams_coupled","PazyWingUVLMStatic.jl"))

# Flow condition
airspeed = 15.0 # m/s
airDensity = 1.225 # kg/m^3
angleOfAttack = 3.0 # deg

# UVLM discretization and wake
chordwisePanels = 2
spanwisePanels = 3
maximumWakeRows = 6

# Solve static equilibrium
problem = run_pazy_wing_uvlm_static(; airspeed=airspeed,density=airDensity,angle_of_attack=deg2rad(angleOfAttack),
    chordwise_panels=chordwisePanels,spanwise_panels=spanwisePanels,symmetric_wing=true,maximum_wake_rows=maximumWakeRows,
    core_radius=1e-3,wake_shedding_fraction=0.1,aerodynamic_interaction=true,
    maximum_aerodynamic_time=0.3,minimum_aerodynamic_time=0.02,
    aerodynamic_window_time=0.01,aerodynamic_force_tolerance=1e-4,
    aerodynamic_circulation_tolerance=1e-4,maximum_static_iterations=60,
    static_relaxation=0.5,geometry_tolerance=1e-5,load_tolerance=1e-4,
    consecutive_equilibrium_iterations=2,newton_maximum_iterations=50,
    newton_absolute_tolerance=1e-8,newton_relative_tolerance=1e-8,
    newton_display_iterations=false,progress_frequency=1000)
problem.converged || error("Pazy static test run did not converge")

# Tip displacement, tip twist and applied nodal loads
tipDisplacement = problem.tip_displacement_A
tipTwist = problem.tip_twist_degrees
appliedNodalLoads = problem.applied_nodal_loads
