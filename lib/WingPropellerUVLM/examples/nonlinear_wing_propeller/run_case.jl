# Nonlinear wing–propeller response (AeroBeams beam + UVLM) of the Chang, Pazy, Xu or Bohnisch case.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/run_case.jl
#
# A parameter left as nothing takes the reference value of the case file:
# cases/chang_case.jl, cases/pazy_case.jl, cases/xu_case.jl or cases/bohnisch_case.jl.
# The parameters of one case only are marked; setting one that the selected case
# does not use is an error.
# Lengths in metres, time in seconds, angles in degrees, masses in kg, moments in N m.

if !isdefined(@__MODULE__,:NonlinearWingPropeller)
    include(joinpath(@__DIR__,"src","NonlinearWingPropeller.jl"))
end
using .NonlinearWingPropeller
using WingPropellerUVLM: given_settings,override_settings

# Reference case
caseName = :chang # :chang, :pazy, :xu or :bohnisch
# Propeller of the Pazy case. The other cases keep their own propeller (Chang's, Xu's or
# Bohnisch's), and this line is ignored for them. The design also sets the default operation,
# nacelle and mount (README.md, "Pazy wing with a windmilling propeller").
pazyPropeller = :bohnisch_blade # :bohnisch_blade (configuration A, benchmark: 4 blades, Bohnisch's chord
                                # and twist, constant rpm), :practical_blade (configuration B: 3 blades,
                                # c/R 0.17, helical P/D 2, constant pitch) or :xu_scaled (Xu's rotor scaled).

# Support and initial state
support = nothing # Chang: :reduced (assumed mode), :rigid_pylon or :beam_pylon. Pazy: :rigid_pylon
                  # or :beam_pylon. Xu and Bohnisch: :rigid_pylon.
initialization = nothing # :mean_equilibrium (loaded wing) or :unloaded

# Wing discretization
structuralElements = nothing # Xu and Bohnisch. Chang and Pazy: set by the panels and the Pazy mesh.
wingSpanwisePanels = nothing # Chang: also the number of structural wing elements.
wingChordwisePanels = nothing

# Propeller discretization and installation
propellerRadialPanels = nothing
propellerChordwisePanels = nothing
attachmentEta = nothing # Root=0, tip=1. Chang: one entry per propeller, e.g. [0.42,0.83].

# Propeller operation
rpm = nothing # Chang: at trimSpeed. Bohnisch and Pazy (:constant_rpm): held as the airspeed changes.
trimSpeed = nothing # Chang, m/s.
advanceRatio = nothing # Xu: J = pi*V/(Omega*R), held. Pazy (:constant_pitch): J = V/(nD) held instead of
                       # the windmilling J of beta75.
beta75 = nothing # Pazy, Xu and Bohnisch: blade angle at 0.75R. Pazy: nothing gives windmilling (zero torque).
trimCondition = nothing # Bohnisch: :windmilling or :thrusting (trim table, 100-150 m/s), or :fixed.
speedPolicy = nothing # Chang: :fixed_advance_ratio or :fixed_rpm as the airspeed changes.
propellerOperation = nothing # Pazy: :constant_rpm (rpm held, beta75 trimmed) or :constant_pitch (beta75 held,
                             # the rpm follows the airspeed); nothing: :constant_rpm for :bohnisch_blade,
                             # :constant_pitch for :practical_blade.
referenceSpeed = nothing # Pazy, m/s: with rpm, the operating point of the default :constant_pitch beta75.

# Pazy: similarity scaling from Xu's case (nacelle, mount, :xu_scaled rotor), and the rotor of
# pazyPropeller (nothing: the value of that design; a new blade needs run_windmilling_trim.jl)
lengthScale = nothing # Pazy semispan / Xu's: 0.55/5.7.
velocityScale = nothing # Pazy airspeed / Xu's: 0.55 (77 m/s -> 42.35 m/s).
densityScale = nothing # Pazy air density / Xu's: 1.225/0.96287.
propellerRadius = nothing
bladeChord = nothing
blades = nothing # Any number; the Pazy reference is 4 (:bohnisch_blade) or 3 (:practical_blade).
pitchOverDiameter = nothing # Pazy :practical_blade: geometric pitch P/D of the blade (2.0).

# Nacelle and mount: one rigid body with the rotor (Pazy and Xu; Pazy: nothing is Xu's value, scaled)
nacelleModel = nothing # Pazy: :bohnisch_masses, :components or :xu_scaled; nothing: that of the rotor design.
nacelleDrive = nothing # Pazy :components: :powered (motor) or :unpowered (bearing hub).
nacelleMass = nothing # Pazy: also scales the first moment and inertias left as nothing (:xu_scaled).
nacelleFirstMoment = nothing # About the pivot; negative upstream.
nacelleInertia = nothing # Pitch/yaw inertia about the pivot. Bohnisch: transverse inertia.
spinInertia = nothing # Rotor polar inertia. Also Bohnisch.
# Mount stiffness, N m/rad (Pazy and Bohnisch). Pazy: nothing gives the default of the rotor design,
# 4.72 (:bohnisch_blade) or 9.91 (:practical_blade), isolated whirl at 90 m/s with their default
# operation; README.md, "Mount stiffness", lists the isolated whirl-flutter speed of each stiffness.
pitchStiffness = nothing
yawStiffness = nothing
mountFrequency = nothing # Hz, nacelle on the rigid wing: K = I_P (2 pi f)^2 for a stiffness left as nothing
                         # (Pazy and Xu; Xu scaled: 39.9 Hz).
stiffnessRatio = nothing # Pazy: multiplies the mount stiffness (1).
lockedMount = nothing # Pazy: true holds the nacelle rigidly on the wing node (support = :rigid_pylon).
mountDamping = nothing # Damping ratio of the mount. Also Bohnisch.
# Bohnisch: rotor and motor masses
rotorMass = nothing
motorMass = nothing
pylonElements = nothing # Pazy, support = :beam_pylon.

# Flow condition
freestreamSpeed = nothing # m/s
airDensity = nothing # kg/m^3
angleOfAttack = nothing # Freestream incidence.
sideslip = nothing # Chang.

# UVLM
interaction = nothing # true: wing–propeller aerodynamic influence.
coreRadius = nothing # Fixed finite-core radius in m.
wakeWingChords = nothing # Retained wing wake length, in wing chords.
wakePropellerRevolutions = nothing # Retained propeller wake length, in rotor revolutions.

# Pitch-moment pulse on the pylon or nacelle
impulseRotor = nothing # Chang: propeller index receiving the pulse.
impulseMagnitude = nothing # Peak pitch moment; 0 gives the unperturbed response. Pazy: nothing scales it with K.
impulseStaticRotation = nothing # Pazy: static mount rotation (deg) under the default peak moment.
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

# Parameters of some cases only: an error if set for another case
caseParameters = (; structuralElements,rpm,trimSpeed,advanceRatio,beta75,trimCondition,speedPolicy,
    propellerOperation,referenceSpeed,pitchOverDiameter,nacelleModel,nacelleDrive,impulseStaticRotation,
    lengthScale,velocityScale,densityScale,propellerRadius,bladeChord,blades,nacelleMass,
    nacelleFirstMoment,nacelleInertia,spinInertia,mountFrequency,stiffnessRatio,lockedMount,mountDamping,
    rotorMass,motorMass,pitchStiffness,yawStiffness,pylonElements,sideslip,impulseRotor)
caseUses = (;
    chang=(:rpm,:trimSpeed,:speedPolicy,:sideslip,:impulseRotor),
    pazy=(:rpm,:advanceRatio,:beta75,:propellerOperation,:referenceSpeed,:pitchOverDiameter,:nacelleModel,
        :nacelleDrive,:impulseStaticRotation,:lengthScale,
        :velocityScale,:densityScale,:propellerRadius,:bladeChord,:blades,:nacelleMass,:nacelleFirstMoment,:nacelleInertia,:spinInertia,
        :mountFrequency,:stiffnessRatio,:lockedMount,:pitchStiffness,:yawStiffness,:mountDamping,:pylonElements),
    xu=(:structuralElements,:advanceRatio,:beta75,:nacelleMass,:nacelleFirstMoment,:nacelleInertia,
        :spinInertia,:mountFrequency,:mountDamping),
    bohnisch=(:structuralElements,:rpm,:trimCondition,:beta75,:rotorMass,:motorMass,:spinInertia,
        :nacelleInertia,:pitchStiffness,:yawStiffness,:mountDamping))
unused = setdiff(keys(given_settings(caseParameters)),getproperty(caseUses,caseName))
isempty(unused) || error("Not parameters of the $caseName case: ",join(unused,", "))

# Settings: the case file values, replaced by the parameters set above
configuration = reference_parameters(caseName; given_settings((; support,initialization_mode=initialization))...)
configuration = override_settings(configuration;
    wing=(; spanwise_panels=wingSpanwisePanels,chordwise_panels=wingChordwisePanels),
    propeller=(; radial_panels=propellerRadialPanels,chordwise_panels=propellerChordwisePanels,
        attachment_eta=attachmentEta),
    simulation=(; freestream_speed_mps=freestreamSpeed,air_density_kgpm3=airDensity,
        angle_of_attack_deg=angleOfAttack,azimuth_step_deg=azimuthStep,end_time_s=endTime,
        interaction_on=interaction),
    aerodynamic=(; core_radius_m=coreRadius),
    wake=(; wing_chords=wakeWingChords),
    excitation=(; impulse_magnitude_nm=impulseMagnitude,impulse_duration_s=impulseDuration,
        impulse_start_s=impulseStart),
    solver=(; maximum_coupling_iterations=couplingIterations,coupling_relaxation=couplingRelaxation,
        maximum_newton_iterations=newtonIterations,surface_velocity=surfaceVelocity),
    output=(; label=outputLabel,write_results=writeResults,plot_results=plotResults))
# The groups and keys that differ between the case files
if caseName == :chang
    configuration = override_settings(configuration;
        propeller=(; rotation_rpm=rpm,trim_speed_mps=trimSpeed),
        simulation=(; sideslip_deg=sideslip),
        wake=(; retained_revolutions_propeller=wakePropellerRevolutions),
        excitation=(; impulse_rotor=impulseRotor),
        solver=(; speed_policy=speedPolicy))
elseif caseName == :pazy
    configuration = override_settings(configuration;
        scaling=(; length_scale=lengthScale,velocity_scale=velocityScale,density_scale=densityScale),
        propeller=(; design=pazyPropeller,operation=propellerOperation,radius_m=propellerRadius,
            chord_m=bladeChord,blades,pitch_over_diameter=pitchOverDiameter,rpm,advance_ratio=advanceRatio,beta75_deg=beta75,
            reference_speed_mps=referenceSpeed),
        nacelle=(; model=nacelleModel,drive=nacelleDrive,mass_kg=nacelleMass,first_moment_kgm=nacelleFirstMoment,
            pitch_yaw_inertia_kgm2=nacelleInertia,spin_inertia_kgm2=spinInertia,
            mounting_frequency_hz=mountFrequency,pitch_stiffness_nm_per_rad=pitchStiffness,
            yaw_stiffness_nm_per_rad=yawStiffness,stiffness_ratio=stiffnessRatio,locked=lockedMount,
            damping_ratio=mountDamping),
        excitation=(; impulse_static_rotation_deg=impulseStaticRotation),
        wake=(; retained_revolutions_propeller=wakePropellerRevolutions),
        pylon=(; elements=pylonElements))
elseif caseName == :xu
    configuration = override_settings(configuration;
        wing=(; structural_elements=structuralElements),
        propeller=(; advance_ratio=advanceRatio,beta75_deg=beta75),
        structural=(; mass_kg=nacelleMass,pitch_yaw_first_moment_kgm=nacelleFirstMoment,
            pitch_yaw_inertia_kgm2=nacelleInertia,spin_inertia_kgm2=spinInertia,
            mounting_frequency_hz=mountFrequency,damping_ratio=mountDamping),
        wake=(; propeller_revolutions=wakePropellerRevolutions))
else # :bohnisch
    configuration = override_settings(configuration;
        wing=(; structural_elements=structuralElements),
        propeller=(; rpm,trim_condition=trimCondition,beta75_deg=beta75),
        structural=(; rotor_mass_kg=rotorMass,motor_mass_kg=motorMass,spin_inertia_kgm2=spinInertia,
            transverse_inertia_kgm2=nacelleInertia,pitch_stiffness_nm_per_rad=pitchStiffness,
            yaw_stiffness_nm_per_rad=yawStiffness,propeller_damping_ratio=mountDamping),
        wake=(; propeller_revolutions=wakePropellerRevolutions))
end

# Problem
problem = create_NonlinearWingPropellerProblem(configuration)

# Solve
solve!(problem)
results = problem.results
