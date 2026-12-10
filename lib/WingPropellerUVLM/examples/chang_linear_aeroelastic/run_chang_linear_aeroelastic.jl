# Chang wing–propeller aeroelastic response (linear structure, UVLM).
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/run_chang_linear_aeroelastic.jl
#
# A parameter left as nothing takes the reference value of chang_case.jl.
# Lengths in metres, time in seconds, angles in degrees, moments in N m.

if !isdefined(@__MODULE__,:ChangAeroelastic) ||
   !isdefined(ChangAeroelastic,:load_chang_configuration)
    include(joinpath(@__DIR__,"src","ChangAeroelastic.jl"))
end
using .ChangAeroelastic
using .ChangAeroelastic: export_chang_organized_history
using WingPropellerUVLM: given_settings,override_settings

# Placement and operating condition
placement = nothing # :single, :BF, :BE or :BD (B: outboard station at 83% semispan)
operatingCondition = nothing # :windmilling or :thrusting (trim RPM of the twin placements)
attachmentEta = nothing # Replaces the placement stations, e.g. [0.42,0.83]. Root=0, tip=1.
rpm = nothing # Rotor speed at trimSpeed. The advance ratio is held as the airspeed changes.
trimSpeed = nothing # m/s

# Wing discretization
wingSpanwisePanels = nothing # Also the number of structural beam elements.
wingChordwisePanels = nothing

# Propeller discretization
propellerRadialPanels = nothing
propellerChordwisePanels = nothing

# Flow condition
freestreamSpeed = nothing # m/s
airDensity = nothing # kg/m^3
angleOfAttack = nothing
sideslip = nothing

# UVLM
interaction = nothing # true: wing–propeller and propeller–propeller aerodynamic influence.
coreRadius = nothing # Fixed finite-core radius in m.
segmentCoreFactor = nothing # Setting a factor selects the law
chordCoreFactor = nothing # radius = max(segment factor * segment length, chord factor * chord).
wakeWingChords = nothing # Retained wing wake length, in mean wing chords.
wakePropellerRevolutions = nothing # Retained propeller wake length, in rotor revolutions.

# Pitch-impulse excitation
impulsePropellers = nothing # Twin placements: [1] inboard, [2] outboard, [1,2] both.
impulseMagnitude = nothing # Peak pitch moment per selected propeller.
impulseDuration = nothing
impulseStart = nothing # Default: after the trim revolutions of the case file.

# Time
azimuthStep = nothing # Rotor angle advanced per time step.
endTime = nothing

# Structural integration and aeroelastic coupling
timeIntegrator = nothing # :newmark_beta or :generalized_alpha
newmarkAlpha = nothing
rhoInfinity = nothing # Generalized-alpha spectral radius.
couplingScheme = nothing # :loose_explicit or :implicit_predictor_corrector
couplingIterations = nothing
couplingRelaxation = nothing

# Output
outputDirectory = nothing # Default: output/ next to this script.
outputLabel = nothing
plotResults = nothing
animateWake = nothing

# Settings: the case file values, replaced by the parameters set above
settings = chang_case_defaults(; given_settings((; placement,operating_condition=operatingCondition))...)
settings = override_settings(settings;
    wing=(; spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels),
    propeller=(; radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels,
        attachment_eta=attachmentEta,rotation_rpm=rpm,trim_speed_mps=trimSpeed),
    simulation=(; freestream_speed_mps=freestreamSpeed,air_density_kgpm3=airDensity,
        angle_of_attack_deg=angleOfAttack,sideslip_deg=sideslip,azimuth_step_deg=azimuthStep,
        end_time_s=endTime,interaction_on=interaction,impulse_propeller_indices=impulsePropellers),
    aerodynamic=(; core_radius_m=coreRadius,segment_core_factor=segmentCoreFactor,
        chord_core_factor=chordCoreFactor),
    wake=(; wing_chords=wakeWingChords,retained_revolutions_propeller=wakePropellerRevolutions),
    excitation=(; impulse_magnitude_nm=impulseMagnitude,impulse_duration_s=impulseDuration,
        impulse_start_s=impulseStart),
    integration=(; time_integrator=timeIntegrator,newmark_alpha=newmarkAlpha,rho_inf=rhoInfinity),
    coupling=(; scheme=couplingScheme,maximum_iterations=couplingIterations,
        relaxation=couplingRelaxation),
    output=(; directory=outputDirectory,label=outputLabel,plot_results=plotResults,
        animate_wake=animateWake))
config = load_chang_configuration(settings)

# Twin placements: label the output files with placement, speed, RPM and interaction
eta = sort(config.propeller.attachment_eta)
if length(eta) == 2 && isnothing(outputLabel)
    placementName = get(Dict((0.18,0.83)=>"BF",(0.28,0.83)=>"BE",(0.42,0.83)=>"BD"),
        Tuple(eta),"eta_" * join(eta,"_"))
    interactionName = config.simulation.interaction_on ? "interaction_on" : "interaction_off"
    label = join((config.output.label,placementName,"$(config.simulation.freestream_speed_mps)mps",
        "$(config.propeller.rotation_rpm)rpm",interactionName),"_")
    config = merge(config,(; output=merge(config.output,(; label))))
end

# Problem
problem = create_ChangProblem(config)

# Solve
solve!(problem)
results = problem.results
historyLabel = length(config.propeller.attachment_eta) == 2 ? config.output.label * "_history" : nothing
organized = export_chang_organized_history(problem; history_label=historyLabel)
