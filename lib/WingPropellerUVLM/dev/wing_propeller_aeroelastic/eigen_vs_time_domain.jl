# Two flutter points from time histories: eigenvalue versus time-domain damping.
#
# Ground truth is the eigenvalue model of the Chang wing with two propellers in
# main_vgf_chang.jl (Peters wing aerodynamics, Rodden propeller derivatives,
# flexible-pylon modal reduction, Ω = U/(μR)). Its state matrix Z(U) gives
#   - the eigenvalue branches, labelled and tracked as in main_vgf_chang.jl;
#   - the exact free response after a pylon-pitch kick, x(t) = Σ v_k c_k e^{λ_k t},
#     which is treated like a UVLM history: moving block on each propeller's pitch
#     from the kick to the end of the record, and ERA on the four pylon channels.
# Because the response is an exact sum of eigenmodes, the share of each whirl branch
# in each propeller's pitch history is printed too.
#
# Run with the global Julia 1.11 environment (it has the packages of the model):
#   julia +release lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/eigen_vs_time_domain.jl

using LinearAlgebra, Printf, Statistics, DelimitedFiles, Plots
using QuadGK, SpecialFunctions, FastGaussQuadrature, Hungarian

# ---- parameters ----
const MODEL_DIRECTORY = raw"c:\Users\Acer\Documents\João Tavares\Doutorado EESC\Models\Wing + Propeller\Chang_VFS\wing_prop"
const EIGEN_SPEEDS = 1.0:1.0:100.0         # URange of main_vgf_chang.jl
const SEED_MODES = 8                       # in-vacuo modes that seed the tracked branches
const TIME_SPEEDS = 66.0:1.0:88.0          # speeds of the free responses (on the eigen grid)
const TIME_STEP = 2e-3                     # s, sampling of the free responses
const RECORD_LENGTHS = (5.0, 10.0, 20.0)   # s, from the kick
const WINDOW_SHIFTS = (0.0, 0.5, 1.0)      # s, later window starts for the validity check
const ERA_SETTINGS = (order=24, rows=120, decimate=0.01, band=(1.0, 15.0))
const SNAPSHOT_SPEED = 77.0                # m/s, time-history figure: between the two flutter points
# Modes above this frequency are left out of the free responses. With propellers, Z(U)
# has unstable modes at about 119 Hz, 312 Hz, 1.27 kHz and 20.8 kHz from 10 m/s on
# (wing in-plane/torsion at the tip, ξ = 0); none without propellers. They are not
# tracked in main_vgf_chang.jl but would swamp a simulated history.
const MODE_CUTOFF_HZ = 30.0
const OUTPUT_DIRECTORY = joinpath(@__DIR__, "output", "eigen_vs_time_domain")
const BLAS_THREADS = 2                     # leaves cores for UVLM runs on the same machine

BLAS.set_num_threads(BLAS_THREADS)

# ---- model: the three function files and sections 1-4 of main_vgf_chang.jl ----
include(joinpath(MODEL_DIRECTORY, "Utilities_corrected.jl"))
include(joinpath(MODEL_DIRECTORY, "corrected_structural_matrices_multi_prop_2.jl"))
include(joinpath(MODEL_DIRECTORY, "state_space_aeroelastic_corrected_multi_prop.jl"))
let source = read(joinpath(MODEL_DIRECTORY, "main_vgf_chang.jl"), String)
    cut(from, to) = source[first(findfirst(from, source)):first(findfirst(to, source))-1]
    include_string(Main, cut("function interpolate_1d", "@time begin"))
    include_string(Main, cut("# --- 1. Global Parameters", "# --- 5. Pre-Analysis"))
end
include(joinpath(@__DIR__, "WhirlIdentification.jl"))
using .WhirlIdentification

mkpath(OUTPUT_DIRECTORY)
const BLUE, ORANGE, GRAY = colorant"#257de0", colorant"#f47230", colorant"#8a8a8a"

"""Tracked branches of main_vgf_chang.jl, with the pylon amplitudes of each branch."""
function eigen_branches(propellers)
    M, K, _ = state_space(0.0, propellers; get_structural_matrices=true)
    n, np = size(M, 1), length(propellers)
    values, vectors = eigen(Symmetric(K), Symmetric(M))
    order = sortperm(values)
    frequencies = sqrt.(values[order]) ./ 2π
    shapes = vectors[:, order]
    labels = classify_modes(shapes, M, frequencies, np)
    speeds = collect(EIGEN_SPEEDS)
    f, σ, v, _ = redirect_stdout(devnull) do
        extract_physical_modes(speeds, propellers, 25)
    end
    redirect_stdout(devnull) do
        seed_mode_tracker!(f, σ, v, shapes[:, 1:SEED_MODES], n)
    end
    f, σ, v, _ = mode_tracking_hungarian(speeds, f, σ, v, n; α=1.0, β=0.1, γ=0.01)
    pylon = n-2np+1:n
    branches = map(1:SEED_MODES) do k
        λ = [complex(σ[i][k], f[i][k]) for i in eachindex(speeds)]
        amplitude = [norm(v[i][pylon[2p-1:2p], k]) for i in eachindex(speeds), p in 1:np]
        phase = [rad2deg(angle(v[i][pylon[2p], k] / v[i][pylon[2p-1], k])) for i in eachindex(speeds), p in 1:np]
        (label=labels[k], invacuo_hz=frequencies[k], λ, amplitude, phase)
    end
    return (; speeds, branches, n, np)
end

"""First speed where y crosses zero upwards (linear interpolation), NaN if none."""
function upward_crossing(x, y)
    i = findfirst(j -> isfinite(y[j]) && isfinite(y[j+1]) && y[j] <= 0 < y[j+1], 1:length(y)-1)
    return isnothing(i) ? NaN : x[i] - y[i] * (x[i+1] - x[i]) / (y[i+1] - y[i])
end

"""
Free response to a unit pitch rate of propeller j (all other states at rest),
as the eigen-expansion over the modes below MODE_CUTOFF_HZ. Returns time, the pylon
channels (θ1 ψ1 θ2 ψ2 …), the eigenvalues and the modal weights W (channel × mode),
so that y(t) = Re Σ_k W[:,k] e^{λ_k t}.
"""
function free_response(Z, n, np, j, T)
    E = eigen(Z)
    x0 = zeros(size(Z, 1))
    x0[2n - 2np + 2j - 1] = 1.0
    c = E.vectors \ x0
    residual = norm(E.vectors * c - x0)
    W = E.vectors[n-2np+1:n, :] .* transpose(c)
    t = collect(0.0:TIME_STEP:T)
    Y = zeros(length(t), 2np)
    for k in eachindex(E.values)
        abs(imag(E.values[k])) / 2π <= MODE_CUTOFF_HZ || continue
        maximum(abs, @view W[:, k]) > 1e-14 || continue
        e = exp.(E.values[k] .* t)
        for ch in 1:2np
            Y[:, ch] .+= real.(W[ch, k] .* e)
        end
    end
    return (; t, Y, λ=E.values, W, residual)
end

"""
ERA modes labelled like classify_modes: the dominant propeller (larger pitch/yaw
amplitude) and the whirl direction from the sign of the ψ/θ phase. `bwSign` is the
sign of that phase for backward whirl in this model's convention (from the eigenvectors).
"""
function era_whirl(t, Y, T, np, bwSign)
    modes = era_modes(t, Y, (0.0, T); ERA_SETTINGS...)
    labelled = map(modes) do m
        a = [norm(m.shape[2p-1:2p]) for p in 1:np]
        p = argmax(a)
        phase = angle(m.shape[2p] / m.shape[2p-1])
        merge(m, (propeller=p, amplitude=a[p], backward=sign(phase) == bwSign))
    end
    pick(p, backward) = (c = filter(m -> m.propeller == p && m.backward == backward, labelled);
        isempty(c) ? (f=NaN, σ=NaN) : c[argmax([m.amplitude for m in c])])
    return [(bw=pick(p, true), fw=pick(p, false)) for p in 1:np], labelled
end

# ---- 1. eigenvalue branches: twin, and each propeller alone ----
configurations = [("twin", [prop_1, prop_2]), ("inboard alone", [prop_1]), ("outboard alone", [prop_2])]
eigenResults = Dict{String,Any}()
println("Eigenvalue branches (main_vgf_chang.jl pipeline); propeller nodes ",
    prop_1.position_node, " and ", prop_2.position_node)
for (name, propellers) in configurations
    result = eigen_branches(propellers)
    eigenResults[name] = result
    println("\n=== ", name)
    @printf("  %-10s %9s %11s %10s %s\n", "branch", "in vacuo", "flutter", "f flutter", "pylon amplitude at flutter (P1, P2), ψ/θ phase")
    for b in result.branches
        Vf = upward_crossing(result.speeds, real.(b.λ))
        if isnan(Vf)
            @printf("  %-10s %7.3f Hz %11s\n", b.label, b.invacuo_hz, "stable")
            continue
        end
        i = argmin(abs.(result.speeds .- Vf))
        relative = b.amplitude[i, :] ./ maximum(b.amplitude[i, :])
        @printf("  %-10s %7.3f Hz %7.2f m/s %7.3f Hz  %s  %s\n", b.label, b.invacuo_hz, Vf,
            imag(b.λ[i]) / 2π, string(round.(relative; digits=2)), string(round.(b.phase[i, :]; digits=0)))
    end
end

# The whirl branches of the twin case that go unstable, named by the dominant pylon.
twin = eigenResults["twin"]
unstable = [b for b in twin.branches if !isnan(upward_crossing(twin.speeds, real.(b.λ)))]
firstUnstable(b) = findfirst(>(0), real.(b.λ))
dominant(b) = argmax(b.amplitude[firstUnstable(b), :])
inboardBranch = unstable[findfirst(b -> dominant(b) == 1, unstable)]
outboardBranch = unstable[findfirst(b -> dominant(b) == 2, unstable)]
bwSign = sign(inboardBranch.phase[firstUnstable(inboardBranch), 1])
branchSigma(b, V) = real(b.λ[findfirst(==(V), twin.speeds)])
branchLambda(b, V) = b.λ[findfirst(==(V), twin.speeds)]
VfIn = upward_crossing(twin.speeds, real.(inboardBranch.λ))
VfOut = upward_crossing(twin.speeds, real.(outboardBranch.λ))
@printf("\nreference: inboard branch %s %.2f m/s, outboard branch %s %.2f m/s\n",
    inboardBranch.label, VfIn, outboardBranch.label, VfOut)

# ---- 2. free responses, moving block and ERA ----
speeds = collect(TIME_SPEEDS)
Tmax = maximum(RECORD_LENGTHS)
rows = []
snapshot = nothing
for V in speeds
    global snapshot
    Z = state_space(V, [prop_1, prop_2])
    λin, λout = branchLambda(inboardBranch, V), branchLambda(outboardBranch, V)
    for kicked in 1:2
        r = free_response(Z, twin.n, twin.np, kicked, Tmax)
        r.residual < 1e-6 || @warn "eigen-expansion residual $(r.residual) at $V m/s"
        kin, kout = argmin(abs.(r.λ .- λin)), argmin(abs.(r.λ .- λout))
        # amplitude of each branch in each propeller's pitch at the kick
        share = [2abs(r.W[2p-1, k]) for p in 1:2, k in (kin, kout)]
        V == SNAPSHOT_SPEED && kicked == 2 && (snapshot = (r, kin, kout))
        for T in RECORD_LENGTHS
            keep = r.t .<= T + 1e-9
            t, Y = r.t[keep], r.Y[keep, :]
            mb = [per_channel_moving_block(t, Y[:, 2p-1], (0.0, T)).summary for p in 1:2]
            spread = [moving_block_validity(t, Y[:, 2p-1], (0.0, T); shifts=WINDOW_SHIFTS).spread for p in 1:2]
            era, _ = era_whirl(t, Y, T, 2, bwSign)
            push!(rows, (V=V, kicked=kicked, T=T, σin=real(λin), σout=real(λout),
                fin=imag(λin)/2π, fout=imag(λout)/2π,
                mb1=mb[1].moving_block_lambda_per_s, mb2=mb[2].moving_block_lambda_per_s,
                f1=mb[1].frequency_hz, f2=mb[2].frequency_hz, r2_1=mb[1].fit_r_squared, r2_2=mb[2].fit_r_squared,
                spread1=spread[1], spread2=spread[2], resolution=mb[1].frequency_resolution_hz,
                era1=era[1].bw.σ, era2=era[2].bw.σ, eraf1=era[1].bw.f, eraf2=era[2].bw.f,
                in_P1=share[1, 1], out_P1=share[1, 2], in_P2=share[2, 1], out_P2=share[2, 2]))
        end
    end
    @printf("  %5.1f m/s done\n", V)
end

open(joinpath(OUTPUT_DIRECTORY, "time_domain_damping.csv"), "w") do io
    names = collect(keys(first(rows)))
    println(io, join(names, ","))
    for r in rows
        println(io, join([string(getfield(r, k)) for k in names], ","))
    end
end

# ---- 3. flutter speeds per method ----
records_for(kicked, T) = filter(r -> r.kicked == kicked && r.T == T, rows)
println("\nFlutter speeds (m/s) from the free responses; eigenvalues: inboard ",
    @sprintf("%.2f", VfIn), ", outboard ", @sprintf("%.2f", VfOut))
@printf("  %-34s %10s %10s\n", "method", "inboard", "outboard")
flutterTable = []
for T in RECORD_LENGTHS
    for kicked in 1:2
        s = records_for(kicked, T)
        x = [r.V for r in s]
        mb1, mb2 = upward_crossing(x, [r.mb1 for r in s]), upward_crossing(x, [r.mb2 for r in s])
        era1, era2 = upward_crossing(x, [r.era1 for r in s]), upward_crossing(x, [r.era2 for r in s])
        @printf("  moving block, kick P%d, %4.0f s     %10.2f %10.2f\n", kicked, T, mb1, mb2)
        @printf("  ERA,          kick P%d, %4.0f s     %10.2f %10.2f\n", kicked, T, era1, era2)
        push!(flutterTable, (T, kicked, mb1, mb2, era1, era2))
    end
end
open(joinpath(OUTPUT_DIRECTORY, "flutter_speeds.csv"), "w") do io
    println(io, "record_s,kicked_propeller,moving_block_P1_pitch,moving_block_P2_pitch,era_inboard,era_outboard,eigen_inboard,eigen_outboard")
    for (T, k, a, b, c, d) in flutterTable
        println(io, join((T, k, a, b, c, d, VfIn, VfOut), ","))
    end
end

# How much of the other branch each pitch history contains, at the kick.
println("\nBranch amplitudes in the pitch histories at the kick (kick on the same propeller):")
@printf("  %6s %22s %22s\n", "V", "P1 pitch: in / out", "P2 pitch: out / in")
for V in speeds[1:2:end]
    k1 = only(filter(r -> r.V == V && r.kicked == 1 && r.T == Tmax, rows))
    k2 = only(filter(r -> r.V == V && r.kicked == 2 && r.T == Tmax, rows))
    @printf("  %6.1f %10.3g / %-10.3g %10.3g / %-10.3g\n", V, k1.in_P1, k1.out_P1, k2.out_P2, k2.in_P2)
end

# ---- 4. figure of the P2 history (the V-g-f is made by plot_eigen_vs_time_domain.jl) ----
default(fontfamily="Computer Modern", framestyle=:box, grid=false, legendfontsize=7, guidefontsize=10)
if !isnothing(snapshot)
    r, kin, kout = snapshot
    t = r.t
    part(k, ch) = real.(2 .* r.W[ch, k] .* exp.(r.λ[k] .* t))
    rad = 180 / π
    p1 = plot(t, rad .* r.Y[:, 3]; color=:black, lw=0.8, label="P2 pitch (kick on P2)",
        ylabel="pitch [deg per rad/s kick]", title=@sprintf("%.0f m/s: what the P2 pitch history contains", SNAPSHOT_SPEED),
        titlefontsize=10, legend=:topleft)
    plot!(p1, t, rad .* part(kout, 3); color=ORANGE, lw=1, alpha=0.8, label="outboard branch part")
    plot!(p1, t, rad .* part(kin, 3); color=BLUE, lw=1, alpha=0.8, label="inboard branch part")
    mbFull = per_channel_moving_block(t, r.Y[:, 3], (0.0, Tmax))
    blocks, half = mbFull.diagnostics, mbFull.summary.block_size * TIME_STEP / 2
    p2 = plot(blocks.block_start_s, blocks.log_amplitude; color=:black, lw=1.5, label="moving block ln A, P2 pitch",
        xlabel="time [s]", ylabel="ln amplitude", legend=:topleft)
    for (k, c, name) in ((kout, ORANGE, "outboard"), (kin, BLUE, "inboard"))
        e = log.(2abs(r.W[3, k]) .* exp.(real(r.λ[k]) .* (blocks.block_start_s .+ half)))
        plot!(p2, blocks.block_start_s, e; color=c, ls=:dash, lw=1.2, label="$name branch envelope")
    end
    savefig(plot(p1, p2; layout=(2, 1), size=(900, 650), left_margin=5Plots.mm),
        joinpath(OUTPUT_DIRECTORY, @sprintf("p2_history_%.0f.png", SNAPSHOT_SPEED)))
end
println("\nresults in ", OUTPUT_DIRECTORY)
