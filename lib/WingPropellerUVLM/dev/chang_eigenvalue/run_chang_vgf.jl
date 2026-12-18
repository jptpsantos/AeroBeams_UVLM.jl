# V-g-f analysis of the Chang wing with propellers on flexible pylons (eigenvalue model).
#
# Builds the model of ChangEigenvalueModel.jl, computes the in-vacuo modes, sweeps the
# airspeed and tracks the branches seeded by the first in-vacuo modes (Hungarian
# matching, as in main_vgf_chang.jl). Each flutter crossing is reported with the
# propeller whose pylon dominates the mode there, which separates the inboard and
# outboard flutter points of the twin-propeller wing.
#
# Run from the repository root:
#   julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/run_chang_vgf.jl
#
# Units: SI; airspeed in m/s, damping σ = Re λ in 1/s, frequency in Hz.

using LinearAlgebra, Printf, DelimitedFiles, Plots, ColorSchemes
include(joinpath(@__DIR__, "ChangEigenvalueModel.jl"))
include(joinpath(@__DIR__, "VGFTracking.jl"))

# Configuration
propellerSpanFractions = [0.42, 0.83]   # η of each propeller, moved to the nearest node (0.433, 0.833); [] for the clean wing
advanceRatio = 1.33                      # J = πμ; rotor speed Ω = U/(μR) (main_vgf_chang.jl had 1.29)
machCorrection = :local                  # :local (helical Mach at each blade station) or :fixed (M² = 0.75 everywhere, as main_vgf_chang.jl)

# Sweep and tracking
airspeeds = 1.0:1.0:100.0                # m/s
trackedModes = 6                         # in-vacuo modes that seed the tracked and plotted branches (six line styles)

# Output
outputFolder = joinpath(@__DIR__, "output")
dampingLimits = (-8.0, 4.0)              # 1/s, damping axis of the V-g-f plot
frequencyLimits = (0.0, 25.0)            # Hz, frequency axis of the V-g-f plot

# Model
model = create_chang_eigenvalue_model(; propellerSpanFractions, advanceRatio, machCorrection)
Np = length(model.propellers)
spanFraction(p) = (model.propellers[p].position_node - 1) * model.le / model.span
mkpath(outputFolder)
@printf("Wing mass: %.2f kg in the Chang data, %.2f kg on the %d-element mesh\n",
    model.wingMassOriginal, sum(model.m_node), model.Ne)
for p in 1:Np
    @printf("P%d at node %d (η = %.3f)\n", p, model.propellers[p].position_node, spanFraction(p))
end

# In-vacuo modes
M, K, _ = assemble_structural_matrices(model, 0.0; applyRootBC=true)
check_structural_matrices(M, K)
nStruct = size(M, 1)
eigenvaluesInVacuo, eigenvectorsInVacuo = eigen(Symmetric(K), Symmetric(M))
λInVacuo = real.(eigenvaluesInVacuo)
valid = findall(λ -> isfinite(λ) && λ > 1e-8, λInVacuo)
order = valid[sortperm(sqrt.(λInVacuo[valid]))]
ωInVacuo = sqrt.(λInVacuo[order])
fInVacuo = ωInVacuo ./ 2π
shapesInVacuo = eigenvectorsInVacuo[1:nStruct, order]
modeLabels = classify_modes(shapesInVacuo, M, fInVacuo, Np)

println("\nIn-vacuo modes")
println(" Mode | Label        | f [Hz]")
for i in 1:min(12, length(fInVacuo))
    @printf(" %4d | %-12s | %8.4f\n", i, modeLabels[i], fInVacuo[i])
end
open(joinpath(outputFolder, "natural_frequencies.csv"), "w") do io
    println(io, "mode,label,omega_rad_s,frequency_Hz")
    for i in eachindex(fInVacuo)
        println(io, "$i,$(modeLabels[i]),$(ωInVacuo[i]),$(fInVacuo[i])")
    end
end

# Airspeed sweep and tracking
speeds = collect(airspeeds)
nBranches = min(trackedModes, length(fInVacuo))
println("\nEigenvalues at $(length(speeds)) airspeeds...")
@time untrackedFreqs, untrackedDamps, untrackedVectors = extract_physical_modes(model, speeds)
seed_mode_tracker!(untrackedFreqs, untrackedDamps, untrackedVectors, shapesInVacuo[:, 1:nBranches], nStruct)
println("Tracking...")
@time freqs, damps, vectors = mode_tracking_hungarian(speeds, untrackedFreqs, untrackedDamps, untrackedVectors,
    nStruct; α=1.0, β=0.1, γ=0.01)

branchSigma = [damps[k][b] for k in eachindex(speeds), b in 1:nBranches]
branchFrequency = [freqs[k][b] / 2π for k in eachindex(speeds), b in 1:nBranches]
writedlm(joinpath(outputFolder, "vgf_branches.csv"),
    [reshape(["V_mps"; ["sigma_" * modeLabels[b] for b in 1:nBranches]; ["f_Hz_" * modeLabels[b] for b in 1:nBranches]], 1, :);
     speeds branchSigma branchFrequency], ',')

# Flutter and divergence crossings
crossings = find_flutter_points(speeds, freqs, damps, vectors, 1:nBranches, M, Np)
println("\nInstability crossings of the tracked branches")
println(" Branch (in vacuo) | Type       | Dominant pylon      | V [m/s] | f [Hz]")
for c in crossings
    pylon = c.propeller == 0 ? "-" : @sprintf("P%d η %.3f (%2.0f%%)", c.propeller, spanFraction(c.propeller), 100c.pylonShare)
    @printf(" %-17s | %-10s | %-19s | %7.2f | %6.2f\n", modeLabels[c.branch],
        c.divergence ? "divergence" : "flutter", pylon, c.V, c.frequency)
end
isempty(crossings) && println(" none in $(first(speeds))-$(last(speeds)) m/s")
open(joinpath(outputFolder, "flutter_points.csv"), "w") do io
    println(io, "branch,label,type,propeller,span_fraction,pylon_energy_share,V_mps,f_Hz")
    for c in crossings
        η = c.propeller == 0 ? NaN : spanFraction(c.propeller)
        println(io, "$(c.branch),$(modeLabels[c.branch]),$(c.divergence ? "divergence" : "flutter"),",
            "$(c.propeller),$(η),$(c.pylonShare),$(c.V),$(c.frequency)")
    end
end

# V-g-f plot, in the format of main_vgf_chang.jl: damping above, frequency below,
# darkrainbow colours with six line styles, flutter points marked by black dashed lines
lineStyles = [:solid, :dash, :dot, :dashdot, :dashdotdot, :solid]
modeColors = get(colorschemes[:darkrainbow], LinRange(0, 1, nBranches))
speedBounds = (0.0, maximum(speeds))

frequencyPlot = plot(xlabel="Forward speed (m/s)", ylabel="Frequency (Hz)", xlims=speedBounds,
    ylims=frequencyLimits, legend=false, xticks=0:20:maximum(speeds), tickfontsize=12, legendfontsize=10,
    labelfontsize=14, margin=4Plots.mm)
dampingPlot = plot(xaxis=nothing, ylabel="Damping (1/s)", xlims=speedBounds, ylims=dampingLimits,
    yticks=dampingLimits[1]:2:dampingLimits[2], legend=:bottomright, tickfontsize=12, legendfontsize=10,
    labelfontsize=14, margin=4Plots.mm)

for b in 1:nBranches
    style = lineStyles[mod1(b, length(lineStyles))]
    plot!(frequencyPlot, speeds, branchFrequency[:, b], c=modeColors[b], lw=3, linestyle=style, grid=false)
    plot!(dampingPlot, speeds, branchSigma[:, b], c=modeColors[b], lw=3, linestyle=style,
        label=modeLabels[b], grid=false)
end
hline!(dampingPlot, [0.0], color=:black, style=:dash, lw=1.0, label=nothing)

for c in crossings
    vline!(dampingPlot, [c.V], color=:black, style=:dash, lw=1.0, label=nothing)
    scatter!(dampingPlot, [c.V], [0.0], marker=:diamond, color=modeColors[c.branch], markersize=5, label=nothing)
    if c.divergence
        scatter!(frequencyPlot, [c.V], [0.0], marker=:diamond, color=modeColors[c.branch], markersize=5, label=nothing)
    else
        vline!(frequencyPlot, [c.V], color=:black, style=:dash, lw=1.0, label=nothing)
        hline!(frequencyPlot, [c.frequency], color=:black, style=:dash, lw=1.0, label=nothing)
        scatter!(frequencyPlot, [c.V], [c.frequency], marker=:diamond, color=modeColors[c.branch],
            markersize=5, label=nothing)
    end
end

vgfPlot = plot(dampingPlot, frequencyPlot, layout=(2, 1))
savefig(vgfPlot, joinpath(outputFolder, "vgf.pdf"))
savefig(vgfPlot, joinpath(outputFolder, "vgf.png"))
println("\nResults in $(outputFolder)")
