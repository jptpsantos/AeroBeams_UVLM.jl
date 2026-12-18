# Chang nonlinear case (AeroBeams beam + UVLM) with one propeller, on a small mesh:
# pitch impulse on the rotor, starting from the unloaded wing.
# Needs AeroBeams: run in the examples environment.

@isdefined(NonlinearWingPropeller) ||
    include(joinpath(@__DIR__,"..","..","..","examples","nonlinear_wing_propeller","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller

# Wing and propeller discretization
wingSpanwisePanels = 4
wingChordwisePanels = 2
propellerRadialPanels = 2
propellerChordwisePanels = 2
attachmentEta = [0.5]

# Time and retained wake rows
endTime = 0.015
azimuthStep = 5.0
maximumRowsWing = 8
maximumRowsPropeller = 8

# Excitation
impulseStart = 0.003
impulseDuration = 0.005
impulseMagnitude = 200.0 # N.m

# Coupling
maximumCouplingIterations = 40
couplingRelaxation = 0.7

# Settings: the case file values, replaced by the parameters set above
defaults = reference_parameters(:chang)
config = merge(defaults,(;
    wing=merge(defaults.wing,(; spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels)),
    propeller=merge(defaults.propeller,(; attachment_eta=attachmentEta,radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels)),
    simulation=merge(defaults.simulation,(; end_time_s=endTime,azimuth_step_deg=azimuthStep,interaction_on=true)),
    wake=merge(defaults.wake,(; maximum_rows_wing=maximumRowsWing,maximum_rows_propeller=maximumRowsPropeller)),
    initialization=merge(defaults.initialization,(; mode=:unloaded)),
    excitation=merge(defaults.excitation,(; impulse_start_s=impulseStart,impulse_duration_s=impulseDuration,impulse_magnitude_nm=impulseMagnitude)),
    solver=merge(defaults.solver,(; support=:reduced,maximum_coupling_iterations=maximumCouplingIterations,
        coupling_relaxation=couplingRelaxation,progress_frequency=1000)),
    output=merge(defaults.output,(; write_results=false,plot_results=false))))

# Create and solve problem
problem = create_NonlinearWingPropellerProblem(config)
solve!(problem)
problem.completed || error("Chang nonlinear test run did not complete")

# Time, pylon coordinates eta = [pitch,yaw] and node displacements from the initial positions
# (3 x nodes x steps, flattened, so small deflections are not hidden by the span)
t = problem.time
eta = problem.results[:eta]
nodePositions = problem.results[:node_positions]
nodeDisplacements = nodePositions .- nodePositions[:,:,1:1]
