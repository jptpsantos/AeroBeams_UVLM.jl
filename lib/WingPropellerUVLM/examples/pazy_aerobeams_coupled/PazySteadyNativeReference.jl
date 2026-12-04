# Verify the current create_Pazy default used by dev/Pazy. The historical
# function name is retained for callers of the earlier benchmark.
function verify_pazy_vlm_def(model,airspeed,pitchAngle,sweepAngle)
    wing = model.beams[1]
    nodes = wing.discretization.normalizedNodalPositions
    profile = AeroBeams.tip_loss_function_Pazy(:VLM_tan_fixed,pitchAngle,airspeed,sweepAngle)
    for (i,element) in enumerate(wing.elements)
        distribution = element.aero.loadsDistribution
        midpoint = (nodes[i] + nodes[i+1]) / 2
        @assert isapprox(distribution.ϖMid,profile(midpoint)) "Wrong VLM_tan_fixed factor at Pazy element $i"
    end
end
