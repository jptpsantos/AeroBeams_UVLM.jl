# Chang linear wing-propeller case with two propellers, the impulse on the outboard one, on a small mesh:
# pitch impulse after a quarter-revolution trim average.

@isdefined(ChangAeroelastic) ||
    include(joinpath(@__DIR__,"..","..","..","examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl"))
using .ChangAeroelastic

# Wing and propeller discretization
wingSpanwisePanels = 6
wingChordwisePanels = 2
propellerRadialPanels = 3
propellerChordwisePanels = 2
attachmentEta = [0.42,0.83] # Root=0, tip=1, one entry per propeller

# Retained wake rows
maximumRowsWing = 10
maximumRowsPropeller = 10

# Time
endTime = 0.04

# Excitation
impulsePropellers = [2]
trimRevolutions = 0.25
trimAverageRevolutions = 0.25
impulseStart = 0.015
impulseDuration = 0.01

# Settings: the case file values, replaced by the parameters set above
defaults = chang_case_defaults()
settings = merge(defaults,(;
    wing=merge(defaults.wing,(; spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels)),
    propeller=merge(defaults.propeller,(; radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels,attachment_eta=attachmentEta)),
    simulation=merge(defaults.simulation,(; end_time_s=endTime,impulse_propeller_indices=impulsePropellers)),
    wake=merge(defaults.wake,(; maximum_rows_wing=maximumRowsWing,maximum_rows_propeller=maximumRowsPropeller)),
    excitation=merge(defaults.excitation,(; trim_revolutions=trimRevolutions,trim_average_revolutions=trimAverageRevolutions,
        impulse_start_s=impulseStart,impulse_duration_s=impulseDuration)),
    output=merge(defaults.output,(; directory=mktempdir(),label="test",plot_results=false,animate_wake=false))))

# Create and solve problem
problem = create_ChangProblem(load_chang_configuration(settings))
solve!(problem)

# Accepted displacement states (one row per time step) and coupling iterations
solution = problem.solution
accepted = filter(i -> isassigned(solution.displacement_history,i),eachindex(solution.displacement_history))
displacement = solution.displacement_history[accepted]
couplingIterations = solution.coupling_iterations
