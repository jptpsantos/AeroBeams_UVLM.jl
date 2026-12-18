# Finite-core study for the run_case.jl wing–propeller cases (Chang by default).
# Each case is the run_case.jl configuration with the structure held undeformed,
# marched for a number of rotor revolutions; the wing lift and the rotor loads,
# CT and CQ are averaged over the last revolutions. Cases run sequentially and
# a case already in the summary is skipped, so an interrupted study resumes.
# Run from the repository root with
# julia -t 8 --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/run_core_study.jl
# Plot with plot_core_study.jl. Lengths in metres, angles in degrees.

include(joinpath(@__DIR__,"CoreStudy.jl"))
using .CoreStudy

# Reference case and installation (as in run_case.jl)
caseName = :chang
structuralElements = 30
wingSpanwisePanels = nothing # Default: the number of structural elements.
wingSymmetry = true # true adds the wing + wing-wake images across y=0.
attachmentEta = [0.42,0.83] # Root=0, tip=1.
operatingCondition = :windmilling # :windmilling or :thrusting (Chang trim RPM).
advanceRatio = nothing # nothing: the case-file trim RPM at its trim speed.

# Flow condition
freestreamSpeed = 85 # m/s
airDensity = nothing # kg/m^3
angleOfAttack = nothing
sideslip = nothing
interaction = nothing # nothing: case file (Chang: false). true: wing–propeller interaction.

# Wake length
wakeWingChords = 2 # Mean wing chords.
wakePropellerRevolutions = 1 # Rotor revolutions.

# Time
simulatedRevolutions = 6 # Rotor revolutions marched per case.
averagedRevolutions = 2 # Last revolutions averaged; the change between the last two checks periodicity.

# Reference discretization
wingChordwisePanels = 10
propellerRadialPanels = 10
propellerChordwisePanels = 10
azimuthStep = 5

# Core laws: a number is a fixed radius in m; (segment=a,chord=b) is the factor law
# radius = max(a * segment length, b * chord), evaluated on each surface.
bladeChord = 0.197
fixedCores = bladeChord .* [0.0025,0.005,0.01,0.02,0.04] # 0.49 to 7.9 mm; run_case.jl uses 0.01.
factorCores = [(segment=0.01,chord=0.0),(segment=0.02,chord=0.0),(segment=0.04,chord=0.0)]

# Study families: each fixed core on the reference mesh, the blade chordwise
# mesh and the azimuth step; the factor laws on the reference mesh.
reference = (; wingChordwisePanels,propellerRadialPanels,propellerChordwisePanels,azimuthStep)
cases = vcat(
    [merge(reference,(; core)) for core in fixedCores],
    [merge(reference,(; core,propellerChordwisePanels=n)) for core in fixedCores for n in (5,15)],
    [merge(reference,(; core,azimuthStep=2.5)) for core in fixedCores],
    [merge(reference,(; core)) for core in factorCores])

outputDirectory = joinpath(@__DIR__,"output","core_study_" * string(caseName) * "_eta_" * join(attachmentEta,"_") *
    "_V" * string(freestreamSpeed) * (something(interaction,false) ? "_interaction" : ""))

# Settings
study = (; caseName,structuralElements,wingSpanwisePanels,wingSymmetry,attachmentEta,operatingCondition,
    advanceRatio,freestreamSpeed,airDensity,angleOfAttack,sideslip,interaction,wakeWingChords,
    wakePropellerRevolutions,simulatedRevolutions,averagedRevolutions,cases,outputDirectory)

# Solve
summaryFile = run_core_study(study)
println("summary saved to $summaryFile")
