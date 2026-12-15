# Nonlinear Chang wing–propeller response (AeroBeams beam + UVLM).
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/chang_aerobeams_coupled/run_chang_aerobeams.jl
#
# A parameter left as nothing takes the reference value of chang_aerobeams_case.jl.
# Lengths in metres, time in seconds, angles in degrees, moments in N m.

if !isdefined(@__MODULE__,:ChangAeroBeams)
    include(joinpath(@__DIR__,"src","ChangAeroBeams.jl"))
end
using .ChangAeroBeams
using WingPropellerUVLM: given_settings,override_settings

# Pylon support and initial state
support = nothing # :reduced (Chang assumed mode), :rigid_pylon or :beam_pylon
initialization = nothing # :mean_equilibrium (loaded wing) or :unloaded

# Propeller installation and speed
attachmentEta = nothing # One entry per propeller, e.g. [0.83] or [0.42,0.83]. Root=0, tip=1.
rpm = nothing # Rotor speed at trimSpeed.
trimSpeed = nothing # m/s
speedPolicy = nothing # :fixed_advance_ratio or :fixed_rpm as the airspeed changes.

# Wing discretization
wingSpanwisePanels = nothing # Also the number of structural wing elements.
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
interaction = nothing # true: wing–propeller aerodynamic influence.
coreRadius = nothing # Fixed finite-core radius in m.
wakeWingChords = nothing # Retained wing wake length, in mean wing chords.
wakePropellerRevolutions = nothing # Retained propeller wake length, in rotor revolutions.

# Pitch-moment pulse
impulseRotor = nothing # Propeller index receiving the pulse.
impulseMagnitude = nothing # Peak pitch moment; 0 gives the unperturbed response.
impulseDuration = nothing
impulseStart = nothing

# Time
azimuthStep = nothing # Rotor angle advanced per time step.
endTime = nothing # Duration after initialization.

# Fluid–structure coupling
couplingIterations = nothing
couplingRelaxation = nothing # Under-relaxation of the aerodynamic loads, in (0,1].
surfaceVelocity = nothing # :finite_difference (grid difference) or :analytic (nodal and rotor rates, as in SHARPy).
newtonIterations = nothing # Augmented beam/rotor Newton iterations per coupling iteration.

# Output
outputLabel = nothing
writeResults = nothing
plotResults = nothing

# Settings: the case file values, replaced by the parameters set above
configuration = chang_aerobeams_defaults(; given_settings((; support,initialization_mode=initialization))...)
configuration = override_settings(configuration;
    wing=(; spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels),
    propeller=(; radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels,
        attachment_eta=attachmentEta,rotation_rpm=rpm,trim_speed_mps=trimSpeed),
    simulation=(; freestream_speed_mps=freestreamSpeed,air_density_kgpm3=airDensity,
        angle_of_attack_deg=angleOfAttack,sideslip_deg=sideslip,azimuth_step_deg=azimuthStep,
        end_time_s=endTime,interaction_on=interaction),
    aerodynamic=(; core_radius_m=coreRadius),
    wake=(; wing_chords=wakeWingChords,retained_revolutions_propeller=wakePropellerRevolutions),
    excitation=(; impulse_rotor=impulseRotor,impulse_magnitude_nm=impulseMagnitude,
        impulse_duration_s=impulseDuration,impulse_start_s=impulseStart),
    solver=(; speed_policy=speedPolicy,maximum_coupling_iterations=couplingIterations,
        coupling_relaxation=couplingRelaxation,maximum_newton_iterations=newtonIterations,
        surface_velocity=surfaceVelocity),
    output=(; label=outputLabel,write_results=writeResults,plot_results=plotResults))

# Problem
problem = create_ChangAeroBeamsProblem(configuration)

# Solve
solve!(problem)
results = problem.results
