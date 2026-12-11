# Xu wing-propeller case on a small mesh: transient of the aerodynamic loads from rest,
# with loose explicit coupling.

@isdefined(WingPropellerAeroelastic) ||
    include(joinpath(@__DIR__,"..","..","..","examples","wing_propeller_aeroelastic","src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic

# Wing discretization
structuralElements = 10
wingSpanwisePanels = 10
wingChordwisePanels = 3

# Propeller discretization
propellerRadialPanels = 3
propellerChordwisePanels = 2

# UVLM: finite-core factor law, and 10 wake rows on wing and propeller (0.13 revolutions at 5 deg)
segmentCoreFactor = 0.05
chordCoreFactor = 0.02
wakeWingChords = 0.4
wakePropellerRevolutions = 0.13

# Time
endTime = 0.015

# Settings: the case file values, replaced by the parameters set above
defaults = xu_case_defaults()
parameters = merge(defaults,(;
    wing=merge(defaults.wing,(; structural_elements=structuralElements,spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels)),
    propeller=merge(defaults.propeller,(; radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels)),
    simulation=merge(defaults.simulation,(; end_time_s=endTime)),
    aerodynamic=merge(defaults.aerodynamic,(; core_radius_m=nothing,segment_core_factor=segmentCoreFactor,chord_core_factor=chordCoreFactor)),
    wake=(; wing_chords=wakeWingChords,propeller_revolutions=wakePropellerRevolutions)))

# Create and solve problem
problem = create_WingPropellerProblem(create_Xu(parameters),parameters)
solve!(problem)

# Time, displacement and velocity histories (one row per time step)
t = problem.time
displacement = problem.results.displacement_history
velocity = problem.results.velocity_history
