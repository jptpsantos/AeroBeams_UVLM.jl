using AeroBeams

# Pitch angle range [rad]
θRange = unique([vcat(0:0.5:1)...,vcat(1:1:7)...])

# Airspeed range [m/s]
URange = vcat(30:1:120)

# Aerodynamic solver
aeroSolver = Indicial()

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 5e-6
μRod = 5e-5

# Fixed geometrical and discretization properties
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy(; mesh=mesh)

# Number of modes to track
nModes = 5

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 45 : 65

# Initialize outputs
eigensols = Array{EigenSolution}(undef,length(θRange),length(URange))
tip_OOP = Array{Float64}(undef,length(θRange),length(URange))
freqsOsc = Array{Matrix{Float64}}(undef,length(θRange))
dampsOsc = Array{Matrix{Float64}}(undef,length(θRange))
flutterOnsetSpeeds = Array{Vector{Float64}}(undef,length(θRange))
flutterOnsetFreqs = Array{Vector{Float64}}(undef,length(θRange))
flutterOnsetModes = Array{Vector{Int}}(undef,length(θRange))
flutterOnsetDisp = Array{Vector{Float64}}(undef,length(θRange))
flutterOffsetSpeeds = Array{Vector{Float64}}(undef,length(θRange))
flutterOffsetFreqs = Array{Vector{Float64}}(undef,length(θRange))
flutterOffsetModes = Array{Vector{Int}}(undef,length(θRange))
flutterOffsetDisp = Array{Vector{Float64}}(undef,length(θRange))

# Sweep root angle
for (i,θ) in enumerate(θRange)
    # Initialize guess solution
    x0 = zeros(0)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Display progress
        println("Solving for θ = $(round(θ, digits=2)) deg, U = $U m/s")
        # Model
        S0HumpFlutterRegion,_ = create_Pazy(aeroSolver=aeroSolver,pitchAngle=deg2rad(θ),airspeed=U,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,μWing=μWing,μRod=μRod)
        # Create and solve problem
        problem = create_EigenProblem(model=S0HumpFlutterRegion,eigenmethod=eigenmethod,nev=nev,x0=x0)
        solve!(problem)
        # Tip OOP displacement at midchord
        states = problem.loadstepHistory.states
        tipTwist = twist_angle(states[end][nElem].nodal.p2_b, outputUnit=:deg)
        tip_OOP[i,j] = -(states[end][nElem].nodal.u2[1] - chord*(1/2-referenceAxis)*sind(tipTwist))/L*100
        # Eigensolution
        eigensols[i,j] = problem.eigensolution
        # Set initial guess solution for next iteration
        x0 = problem.systemArrays.x
    end
    # Apply mode tracking
    freqs,damps,_ = mode_tracking(eigensols[i,:])
    rads2Hz!(freqs)
    # Get frequencies and dampings of oscillatory modes
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=1e-1, fmax=50, maxTracks=nModes, dropOutsideBounds = aeroSolver isa Inflow)
    # Flutter onset and offset speeds, frequencies and tip OOP displacements
    flutterOnsetSpeeds[i],flutterOnsetFreqs[i],flutterOnsetModes[i],flutterOnsetDisp[i],flutterOffsetSpeeds[i],flutterOffsetFreqs[i],flutterOffsetModes[i],flutterOffsetDisp[i] = find_flutter(URange,freqsOsc[i],dampsOsc[i],tip_OOP[i,:])
end

# Load reference data
rootPitchVelUp = [3, 5, 7]
rootPitchVelDown = [3, 5]
flutterOnsetVelUp = [49, 43, 38]
flutterOffsetVelUp = [58, 51, 46]
flutterOnsetVelDown = [55, 48]
flutterOffsetVelDown = [40, 36]
flutterOnsetDispUp = [23, 24.5, 26]
flutterOnsetDispDown = [28.5, 31.5]

# Additional S0 flutter boundary supplied for comparison (pitch [deg], speeds [m/s])
rootPitchBoundary = collect(0:7)
flutterOnsetBoundary = [64.86324, 59.8385, 53.87532, 49.62273, 46.12834, 43.68957, 41.39455, 39.40835]
flutterOffsetBoundary = [NaN, 75.53082, 65.08811, 58.23257, 53.24555, 49.24637, 46.25815, 44.0223]

## Plots
# Set paths
relPath = "/dev/Pazy/S0/outputs/S0HumpFlutterRegion"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
ts = 10
fs = 16
lfs = 9
lw = 2
ms = 10
ms2 = 4
msw = 0
alpha = 0.45
gr()

# Extract flutter onset and offset data for the hump mode (NaN where the hump mode is not found)
humpMode = 3
UfOn = fill(NaN, length(θRange))
UfOff = fill(NaN, length(θRange))
ufOn = fill(NaN, length(θRange))
ufOff = fill(NaN, length(θRange))
for i in eachindex(θRange)
    for m in eachindex(flutterOnsetModes[i])
        if flutterOnsetModes[i][m] == humpMode
            UfOn[i] = flutterOnsetSpeeds[i][m]
            ufOn[i] = flutterOnsetDisp[i][m]
            break
        end
    end
    for m in eachindex(flutterOffsetModes[i])
        if flutterOffsetModes[i][m] == humpMode
            UfOff[i] = flutterOffsetSpeeds[i][m]
            ufOff[i] = flutterOffsetDisp[i][m]
            break
        end
    end
end

# Angles at which the hump mode flutter region is complete (onset and offset found), per tip loss type
validHump = .!isnan.(UfOn) .& .!isnan.(UfOff) .& .!isnan.(ufOn) .& .!isnan.(ufOff)

# Flutter onset and offset speeds vs root pitch angle
plt1 = plot(xlabel="Airspeed [m/s]", ylabel="Root pitch angle [deg]", xlims=[30,90], ylims=[1,7.25], xticks=collect(30:10:90), yticks=collect(1:1:7), legend=:topright, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
# Draw the provided region first so the AeroBeams region appears in front.
validBoundary = (rootPitchBoundary .>= 1) .& isfinite.(flutterOnsetBoundary) .& isfinite.(flutterOffsetBoundary)
plot!(plt1, Shape(vcat(flutterOnsetBoundary[validBoundary], reverse(flutterOffsetBoundary[validBoundary])), vcat(rootPitchBoundary[validBoundary], reverse(rootPitchBoundary[validBoundary]))), fillcolor=plot_color(:steelblue, 0.35), linecolor=:black, lw=lw, label="AeroBeams (UVLM)")
if any(validHump)
    plot!(Shape(vcat(UfOn[validHump],reverse(UfOff[validHump])),vcat(θRange[validHump],reverse(θRange[validHump]))), fillcolor = plot_color(:red, alpha), lw=lw, label="AeroBeams")
end
scatter!(flutterOnsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label="Test onset up")
scatter!(flutterOffsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:green, ms=ms, msw=msw, label="Test offset up")
scatter!(flutterOnsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label="Test onset down")
scatter!(flutterOffsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:green, ms=ms, msw=msw, label="Test offset down")
display(plt1)
savefig(string(absPath,"/S0$(rodModel)HumpFlutterRegion_flutterBoundaryPitch.pdf"))

# # Flutter onset and offset speeds vs tip OOP displacement for varying root pitch angle
# θ2plot = [0.5,1,2,3,5,7]
# indθ2plot = findall(x -> any(isapprox(x, θ; atol=1e-10) for θ in θ2plot), θRange)
# θcolors = cgrad([:blue, :red], length(θ2plot), categorical=true)
# xθ = [ 5,  9, 12, 14, 16, 17.5]
# yθ = [59, 55, 48, 44, 38, 34]
# plt2 = plot(xlabel="Tip OOP displacement [% semispan]", ylabel="Airspeed [m/s]", xlims=[0,32], ylims=[30,90], xticks=collect(0:5:30), yticks=collect(30:10:90), legend=:bottomleft, tickfont=font(ts), guidefont=font(fs), legendfontsize=10)
# if any(validHump)
#     plot!(Shape(vcat(ufOn[validHump],reverse(ufOff[validHump])),vcat(UfOn[validHump],reverse(UfOff[validHump]))), fillcolor = plot_color(:red, alpha), lw=lw, label=false)
# end
# for (n,ind) in enumerate(indθ2plot)
#     θ = θ2plot[n]
#     plot!(tip_OOP[ind,:], URange, c=θcolors[n], ls=:dash, lw=lw, label=false)
#     annotate!([xθ[n]],[yθ[n]], text("\$$(round(θ2plot[n],digits=1)) ^\\circ\$", 10, :bottom, θcolors[n]))
# end
# scatter!(flutterOnsetDispUp, flutterOnsetVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label=false)
# scatter!(flutterOnsetDispDown, flutterOnsetVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label=false)
# display(plt2)
# savefig(string(absPath,"/S0$(rodModel)HumpFlutterRegion_flutterBoundaryDisp.pdf"))

println("Finished S0HumpFlutterRegion.jl")
