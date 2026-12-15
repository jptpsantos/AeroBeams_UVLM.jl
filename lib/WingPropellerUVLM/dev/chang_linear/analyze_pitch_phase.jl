# Analyze the wing-tip twist and relative pylon pitch in a saved Chang history.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/analyze_pitch_phase.jl
#
# The common exponentially growing/decaying sinusoid is estimated by variable
# projection. Amplitudes refer to the middle of the chosen window.
include(joinpath(@__DIR__,"pitch_phase_analysis.jl"))

# History and fit window (s)
historyFile = joinpath(@__DIR__,"..","..","examples","chang_linear_aeroelastic","output","multi_prop","single_propeller_history.txt")
startTime = 3.0
endTime = 4.9
reviewerCases = false # true: run the reviewer case set of run_pitch_reviewer_analysis instead.

if reviewerCases
    run_pitch_reviewer_analysis()
else
    analyze(historyFile,startTime,endTime)
end
