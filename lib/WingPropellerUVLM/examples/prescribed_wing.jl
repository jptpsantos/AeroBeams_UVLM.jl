# Smallest prescribed-motion use of the UVLM model: a heaving rectangular wing,
# built with the model, operating-point and solver constructors.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/prescribed_wing.jl
#
# Lengths in metres, time in seconds, angles in degrees.
import WingPropellerUVLM as UVLM

# Wing
span = 1.0
chord = 1.0
spanwisePanels = 4
chordwisePanels = 2

# Flow condition
airspeed = 10.0 # m/s
airDensity = 1.225 # kg/m^3
angleOfAttack = 3.0

# Heave motion: z = heaveAmplitude * sin(2 pi heaveFrequency t)
heaveAmplitude = 0.002
heaveFrequency = 2.0 # Hz

# UVLM and time
coreRadius = 0.001
timeStep = 0.005
endTime = 0.05
maximumWakeRows = 10

# Model, operating point and solver
grid,_ = UVLM.wing_to_grid([0.0,0.0],[0.0,span],[0.0,0.0],fill(chord,2),zeros(2),zeros(2),
    spanwisePanels,chordwisePanels)
model = UVLM.create_UVLMModel(; surfaces=[grid],
    reference=UVLM.Reference(1.0,1.0,1.0,zeros(3),10.0),name="Prescribed heaving wing")
operatingPoint = UVLM.create_OperatingPoint(; airspeed,density=airDensity,
    angleOfAttack=deg2rad(angleOfAttack))
aeroSolver = UVLM.create_UVLMSolver(; coreRadius)

function heave_motion(model,t)
    grids = deepcopy(model.grids)
    grids[1][3,:,:] .+= heaveAmplitude * sin(2pi * heaveFrequency * t)
    return grids
end

# Problem and solution
problem = UVLM.create_UVLMDynamicProblem(; model,operatingPoint,aeroSolver,
    timeVector=collect(0.0:timeStep:endTime),maximumWakeRows,surfaceMotion=heave_motion,
    trackingTimeSteps=true,trackingFrequency=1,saveGeometry=false)
UVLM.solve!(problem)

println("Completed: ",problem.results.completed)
println("Last force [N]: ",last(problem.results.forceOverTime))
