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
caseName = :chang # :xu, :bohnisch or :chang

# Wing discretization
structuralElements = 30
wingSpanwisePanels = nothing # Default: the number of structural elements.
wingChordwisePanels = nothing
wingSymmetry = true # true adds the wing + wing-wake images across y=0 (propellers are not mirrored).

# Propeller discretization and installation
propellerRadialPanels = nothing
propellerChordwisePanels = nothing
attachmentEta = [0.42,0.83] # Root=0, tip=1. Chang: one entry per propeller, e.g. [0.42,0.83].

# Propeller operation. Each case has one rotor speed law:
#   Bohnisch: fixed RPM. Xu and Chang: constant advance ratio J = pi*V/(Omega*R).
rpm = nothing # Bohnisch
advanceRatio = nothing # Xu and Chang
operatingCondition = :windmilling # :windmilling or :thrusting. Bohnisch: trimmed beta75 from the trim table.
                            # Chang: trim RPM of the case file. Xu: windmilling only.
beta75 = nothing # Blade angle at 0.75R, Xu and Bohnisch. Bohnisch: runs at this fixed pitch.

# Flow condition
freestreamSpeed = 84 # m/s
airDensity = nothing # kg/m^3
angleOfAttack = nothing
sideslip = nothing

# UVLM
interaction = nothing # true: wing–propeller aerodynamic interaction.
coreRadius = 0.0025 # Fixed finite-core radius in m.
segmentCoreFactor = nothing # Setting a factor selects the law
chordCoreFactor = nothing # radius = max(segment factor * segment length, chord factor * chord).
wakeWingChords = 2 # Retained wing wake length, in mean wing chords.
wakePropellerRevolutions = 1 # Retained propeller wake length, in rotor revolutions.

# Pylon pitch-moment impulse (sin^2 pulse on the mount pitch DOF)
impulsePropellers = [2] # In attachmentEta order, e.g. [1] inboard, [2] outboard, [1,2] both.
                            # Chang default: the last propeller. Xu and Bohnisch: [1].
impulseMagnitude = 1000 # Peak pitch moment per selected propeller, N m. 0 (default): no impulse.
impulseStart = 0.1
impulseDuration = nothing

# Time
azimuthStep = 5 # Rotor angle advanced per time step (fastest rotor).
endTime = 20
verbose = true # Print the time-march progress (about every 1% of the steps).

# Structural load. :total: full aerodynamic load on the undeformed wing from t = 0.
# :perturbation (Chang default): as chang_linear_aeroelastic, the structure is held
# until impulseStart, then carries the load minus its mean over trimAverageRevolutions.
# :trimmed_total: the structure is moved to its static deflection K q = mean full load,
# updated staticDeflectionUpdates times, then released at impulseStart under the full
# load. Needs impulseStart >= updates * (average + ramp revolutions) * rotor period.
# 0 updates: held undeformed, then released under the full load.
structuralLoad = :perturbation
trimAverageRevolutions = nothing # Rotor revolutions averaged into each trim load.
staticDeflectionUpdates = nothing # :trimmed_total. Default 3.
deflectionRampRevolutions = nothing # :trimmed_total: revolutions of each deflection ramp. Default 1.

# Structural integration and aeroelastic coupling
timeIntegrator = :newmark_beta # :newmark_beta or :generalized_alpha
newmarkAlpha = nothing
rhoInfinity = nothing # Generalized-alpha spectral radius.
couplingScheme = :loose_explicit # :loose_explicit or :implicit_predictor_corrector
couplingIterations = nothing
couplingRelaxation = nothing
surfaceVelocity = :analytic # :finite_difference (surface difference over the step) or
                          # :analytic (exact vertex velocities at the end of the step).

# Settings: the case file values, replaced by the parameters set above
parameters = override_settings(reference_parameters(caseName);
    wing=(; symmetric=wingSymmetry),
    simulation=(; freestream_speed_mps=freestreamSpeed,air_density_kgpm3=airDensity,
        angle_of_attack_deg=angleOfAttack,sideslip_deg=sideslip,
        azimuth_step_deg=azimuthStep,end_time_s=endTime,interaction_on=interaction,
        structural_load=structuralLoad),
    aerodynamic=(; core_radius_m=coreRadius,segment_core_factor=segmentCoreFactor,
        chord_core_factor=chordCoreFactor),
    wake=(; wing_chords=wakeWingChords,propeller_revolutions=wakePropellerRevolutions),
    integration=(; time_integrator=timeIntegrator,newmark_alpha=newmarkAlpha,
        generalized_alpha_rho_infinity=rhoInfinity),
    coupling=(; scheme=couplingScheme,maximum_iterations=couplingIterations,
        relaxation=couplingRelaxation,surface_velocity=surfaceVelocity),
    excitation=(; impulse_propeller_indices=impulsePropellers,impulse_magnitude_nm=impulseMagnitude,
        impulse_start_s=impulseStart,impulse_duration_s=impulseDuration,
        trim_average_revolutions=trimAverageRevolutions,static_deflection_updates=staticDeflectionUpdates,
        deflection_ramp_revolutions=deflectionRampRevolutions))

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
solve!(problem; verbose)
results = problem.results

# Time histories: wing tip and propeller mount responses, saved as CSV and PNG in
# output/<case>/V<speed>/, one file pair per propeller attachment. Columns and
# signs of the chang_linear_aeroelastic history: structural DOFs, tip displacement
# w positive down, propeller pitch and yaw as the mount DOFs.
using DelimitedFiles
using WingPropellerUVLM: full_beam_aerodynamic_kinematics
propellerEta = round.(something(attachmentEta,parameters.propeller.attachment_eta); digits=3)
outputFile = joinpath(@__DIR__,"output",string(caseName),
    "V" * replace(string(problem.case.operating_condition.freestream_speed),r"\.0$" => ""),
    "eta_" * join(propellerEta,"_") * "_history.csv")
spanLength = hasproperty(parameters.wing,:span_m) ? parameters.wing.span_m : parameters.wing.semispan_m
propellerCount = length(problem.case.propellers)
header = ["time_s" "tip_displacement_m" "tip_twist_deg" reshape(
    vcat([["propeller_$(i)_pitch_deg","propeller_$(i)_yaw_deg"] for i in 1:propellerCount]...),1,:)]
history = zeros(length(problem.time),length(header))
for (j,q) in enumerate(results.displacement_history)
    # Aerodynamic-frame kinematics: u_z = -w and propeller_yaw = -(yaw DOF)
    k = full_beam_aerodynamic_kinematics(results.structural,q)
    history[j,1:3] .= (problem.time[j],-last(k.u_z),rad2deg(last(k.theta_y)))
    for i in 1:propellerCount
        history[j,2+2i] = rad2deg(k.propeller_pitch[i])
        history[j,3+2i] = -rad2deg(k.propeller_yaw[i])
    end
end
mkpath(dirname(outputFile))
open(outputFile,"w") do io
    println(io,"# span_m=$spanLength propeller_eta=",join(propellerEta,","))
    writedlm(io,header,',')
    writedlm(io,history,',')
end
println("time histories saved to $outputFile")

# Figures (needs Plots in the global Julia environment; the CSV is already saved)
include(joinpath(@__DIR__,"plot_case.jl"))
plot_history(outputFile)
