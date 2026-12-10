# Wing–propeller aeroelastic response of the Xu, Bohnisch or Chang case.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/wing_propeller_aeroelastic/run_case.jl
#
# A parameter left as nothing takes the reference value of the case file:
# cases/xu_case.jl, cases/bohnisch_case.jl or cases/chang_case.jl.
# Lengths in metres, time in seconds, angles in degrees.

include(joinpath(@__DIR__,"src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic

# Reference case
caseName = :bohnisch # :xu, :bohnisch or :chang

# Wing discretization
structuralElements = nothing
wingSpanwisePanels = nothing # Default: the number of structural elements.
wingChordwisePanels = nothing

# Propeller discretization and installation
propellerRadialPanels = nothing
propellerChordwisePanels = nothing
attachmentEta = nothing # Root=0, tip=1. Chang: one entry per propeller, e.g. [0.42,0.83].

# Propeller operation. Each case has one rotor speed law:
#   Bohnisch: fixed RPM. Xu and Chang: constant advance ratio J = pi*V/(Omega*R).
rpm = nothing # Bohnisch
advanceRatio = nothing # Xu and Chang
operatingCondition = nothing # :windmilling or :thrusting. Bohnisch: trimmed beta75 from the trim table.
                            # Chang: trim RPM of the case file. Xu: windmilling only.
beta75 = nothing # Blade angle at 0.75R, Xu and Bohnisch. Bohnisch: runs at this fixed pitch.

# Flow condition
freestreamSpeed = nothing # m/s
airDensity = nothing # kg/m^3
angleOfAttack = nothing
sideslip = nothing

# UVLM
interaction = nothing # true: wing–propeller aerodynamic interaction.
coreRadius = nothing # Fixed finite-core radius in m.
segmentCoreFactor = nothing # Setting a factor selects the law
chordCoreFactor = nothing # radius = max(segment factor * segment length, chord factor * chord).
wakeWingChords = nothing # Retained wing wake length, in mean wing chords.
wakePropellerRevolutions = nothing # Retained propeller wake length, in rotor revolutions.

# Time
azimuthStep = nothing # Rotor angle advanced per time step (fastest rotor).
endTime = nothing

# Structural integration and aeroelastic coupling
timeIntegrator = nothing # :newmark_beta or :generalized_alpha
newmarkAlpha = nothing
rhoInfinity = nothing # Generalized-alpha spectral radius.
couplingScheme = nothing # :loose_explicit or :implicit_predictor_corrector
couplingIterations = nothing
couplingRelaxation = nothing

# Settings: the case file values, replaced by the parameters set above
parameters = override_settings(reference_parameters(caseName);
    simulation=(; freestream_speed_mps=freestreamSpeed,air_density_kgpm3=airDensity,
        angle_of_attack_deg=angleOfAttack,sideslip_deg=sideslip,
        azimuth_step_deg=azimuthStep,end_time_s=endTime,interaction_on=interaction),
    aerodynamic=(; core_radius_m=coreRadius,segment_core_factor=segmentCoreFactor,
        chord_core_factor=chordCoreFactor),
    wake=(; wing_chords=wakeWingChords,propeller_revolutions=wakePropellerRevolutions),
    integration=(; time_integrator=timeIntegrator,newmark_alpha=newmarkAlpha,
        generalized_alpha_rho_infinity=rhoInfinity),
    coupling=(; scheme=couplingScheme,maximum_iterations=couplingIterations,
        relaxation=couplingRelaxation))

# Case
case = create_case(caseName,parameters;
    element_count=structuralElements,wing_spanwise_panels=wingSpanwisePanels,
    wing_chordwise_panels=wingChordwisePanels,propeller_radial_panels=propellerRadialPanels,
    propeller_chordwise_panels=propellerChordwisePanels,propeller_attachment_eta=attachmentEta,
    propeller_rpm=rpm,propeller_advance_ratio=advanceRatio,propeller_beta75_deg=beta75,
    operating_condition=operatingCondition)

# Problem
problem = create_WingPropellerProblem(case,parameters)
println("$caseName: propellers at structural nodes ",getproperty.(problem.case.propellers,:attachment_node),
    ", V = ",problem.case.operating_condition.freestream_speed," m/s, ",length(problem.time)-1," time steps")
hasproperty(problem.case,:trim) &&
    println("$(problem.case.trim.condition) trim: beta75 = ",only(problem.case.propellers).beta75_deg," deg")

# Solve
solve!(problem)
results = problem.results
