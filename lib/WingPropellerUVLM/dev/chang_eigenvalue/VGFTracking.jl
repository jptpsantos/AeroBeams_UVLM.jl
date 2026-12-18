# V-g-f branches of the eigenvalue model: eigenvalues over the airspeed sweep, mode
# labels, seeding by the in-vacuo modes and Hungarian tracking. Ported from
# Utilities_corrected.jl and main_vgf_chang.jl without changes to the algorithms; the
# flutter crossings also report the propeller whose pylon dominates the mode.

using LinearAlgebra, Hungarian

"""
    extract_physical_modes(model, speeds)

Eigenvalues and eigenvectors of Z(U) at each speed: the positive-frequency member of
each complex pair sorted by frequency, then the real roots sorted by damping. Roots
with Re λ ≤ −1000 1/s are left out.
"""
function extract_physical_modes(model, speeds::AbstractVector{<:Number})
    numberOfSpeeds = length(speeds)
    untracked_freqs = Vector{Vector{Float64}}(undef, numberOfSpeeds)
    untracked_damps = Vector{Vector{Float64}}(undef, numberOfSpeeds)
    untracked_eigvects = Vector{Matrix{ComplexF64}}(undef, numberOfSpeeds)

    REAL_ROOT_TOL = 1e-6
    DAMPING_FLOOR = -1000.0

    for (i, U) in enumerate(speeds)
        Z = state_space(model, U)
        eigenvalues, eigenvectors_matrix = eigen(Z)

        osc_freqs = Float64[]
        osc_damps = Float64[]
        osc_vecs = Vector{Vector{ComplexF64}}()
        real_freqs = Float64[]
        real_damps = Float64[]
        real_vecs = Vector{Vector{ComplexF64}}()

        for j in eachindex(eigenvalues)
            λ = eigenvalues[j]
            vec = eigenvectors_matrix[:, j]
            if imag(λ) > REAL_ROOT_TOL
                if real(λ) > DAMPING_FLOOR
                    push!(osc_freqs, imag(λ))
                    push!(osc_damps, real(λ))
                    push!(osc_vecs, vec)
                end
            elseif abs(imag(λ)) <= REAL_ROOT_TOL
                if real(λ) > DAMPING_FLOOR
                    push!(real_freqs, 0.0)
                    push!(real_damps, real(λ))
                    push!(real_vecs, vec)
                end
            end
        end

        osc_order = sortperm(osc_freqs)
        real_order = sortperm(real_damps)
        untracked_freqs[i] = [osc_freqs[osc_order]; real_freqs[real_order]]
        untracked_damps[i] = [osc_damps[osc_order]; real_damps[real_order]]
        current_vecs = [osc_vecs[osc_order]; real_vecs[real_order]]
        untracked_eigvects[i] = isempty(current_vecs) ? Matrix{ComplexF64}(undef, size(Z, 1), 0) : hcat(current_vecs...)
    end

    return untracked_freqs, untracked_damps, untracked_eigvects
end

"""
    classify_modes(eigenvectors, mass_matrix, frequencies, Np)

Label each mode by its dominant kinetic energy: OOPn (w, β), IPn (v, γ), Tn (α),
Axialn (u), or a whirl mode "FWn - Pp"/"BWn - Pp" of the propeller p with the largest
pylon energy (forward when ψ leads θ by 0–180°).
"""
function classify_modes(eigenvectors::AbstractMatrix, mass_matrix::AbstractMatrix,
                        frequencies::AbstractVector, Np::Int)
    n_modes = size(eigenvectors, 2)
    mode_labels = Vector{String}(undef, n_modes)

    oop_order, ip_order, torsion_order, axial_order = 0, 0, 0, 0
    bw_whirl_order = zeros(Int, max(1, Np))
    fw_whirl_order = zeros(Int, max(1, Np))

    num_disp_dofs = size(eigenvectors, 1)
    num_prop_dofs = 2 * Np
    num_wing_dofs_bc = num_disp_dofs - num_prop_dofs

    ndof_local = 6
    idx_axial = 1:ndof_local:num_wing_dofs_bc
    idx_ip_w = 2:ndof_local:num_wing_dofs_bc
    idx_oop_w = 3:ndof_local:num_wing_dofs_bc
    idx_tor = 4:ndof_local:num_wing_dofs_bc
    idx_oop_t = 5:ndof_local:num_wing_dofs_bc
    idx_ip_t = 6:ndof_local:num_wing_dofs_bc

    idx_IP = sort(vcat(collect(idx_ip_w), collect(idx_ip_t)))
    idx_OOP = sort(vcat(collect(idx_oop_w), collect(idx_oop_t)))

    M_wing = mass_matrix[1:num_wing_dofs_bc, 1:num_wing_dofs_bc]

    for i in 1:n_modes
        phi = eigenvectors[1:num_wing_dofs_bc, i]

        phi_axial = zeros(ComplexF64, num_wing_dofs_bc)
        phi_axial[idx_axial] = phi[idx_axial]
        mke_axial = real(phi_axial' * M_wing * phi_axial)

        phi_ip = zeros(ComplexF64, num_wing_dofs_bc)
        phi_ip[idx_IP] = phi[idx_IP]
        mke_ip = real(phi_ip' * M_wing * phi_ip)

        phi_oop = zeros(ComplexF64, num_wing_dofs_bc)
        phi_oop[idx_OOP] = phi[idx_OOP]
        mke_oop = real(phi_oop' * M_wing * phi_oop)

        phi_tor = zeros(ComplexF64, num_wing_dofs_bc)
        phi_tor[idx_tor] = phi[idx_tor]
        mke_tor = real(phi_tor' * M_wing * phi_tor)

        mke_whirl = 0.0
        for p_idx in 1:Np
            p_indices = (num_wing_dofs_bc + 2*(p_idx-1) + 1):(num_wing_dofs_bc + 2*p_idx)
            phi_p = eigenvectors[p_indices, i]
            mke_whirl += real(phi_p' * mass_matrix[p_indices, p_indices] * phi_p)
        end

        energies = [mke_oop, mke_ip, mke_tor, mke_axial, mke_whirl]
        dominant_idx = argmax(energies)

        if dominant_idx == 1
            oop_order += 1
            mode_labels[i] = "OOP$(oop_order)"
        elseif dominant_idx == 2
            ip_order += 1
            mode_labels[i] = "IP$(ip_order)"
        elseif dominant_idx == 3
            torsion_order += 1
            mode_labels[i] = "T$(torsion_order)"
        elseif dominant_idx == 4
            axial_order += 1
            mode_labels[i] = "Axial$(axial_order)"
        elseif dominant_idx == 5 && Np > 0
            prop_energies = zeros(Np)
            for p_idx in 1:Np
                p_indices = (num_wing_dofs_bc + 2*(p_idx-1) + 1):(num_wing_dofs_bc + 2*p_idx)
                phi_p = eigenvectors[p_indices, i]
                prop_energies[p_idx] = real(phi_p' * mass_matrix[p_indices, p_indices] * phi_p)
            end
            dominant_prop_idx = argmax(prop_energies)
            theta_idx = num_wing_dofs_bc + 2*(dominant_prop_idx-1) + 1
            psi_idx = theta_idx + 1

            if abs(eigenvectors[theta_idx, i]) < 1e-12
                phase_diff_deg = 0.0
            else
                phase_diff_deg = rad2deg(angle(eigenvectors[psi_idx, i] / eigenvectors[theta_idx, i]))
            end

            if 0 < phase_diff_deg <= 180
                fw_whirl_order[dominant_prop_idx] += 1
                mode_labels[i] = "FW$(fw_whirl_order[dominant_prop_idx]) - P$(dominant_prop_idx)"
            else
                bw_whirl_order[dominant_prop_idx] += 1
                mode_labels[i] = "BW$(bw_whirl_order[dominant_prop_idx]) - P$(dominant_prop_idx)"
            end
        else
            mode_labels[i] = "Mode $i"
        end
    end

    return mode_labels
end

"""Reorder the roots at the first speed so that the first columns follow the target in-vacuo modes."""
function seed_mode_tracker!(untracked_freqs, untracked_damps, untracked_eigenvectors,
                            target_disp_eigenvectors, n_dofs_struct)
    first_step_disp_eigvects = untracked_eigenvectors[1][1:n_dofs_struct, :]

    n_targets = size(target_disp_eigenvectors, 2)
    n_calculated = size(first_step_disp_eigvects, 2)
    n_match = min(n_targets, n_calculated)

    mac_matrix = zeros(Float64, n_match, n_calculated)
    for i in 1:n_match
        for j in 1:n_calculated
            mac_matrix[i, j] = abs(dot(target_disp_eigenvectors[:, i], first_step_disp_eigvects[:, j]))
        end
    end

    initial_order = Int[]
    for i in 1:n_match
        best_j = argmax(mac_matrix[i, :])
        push!(initial_order, best_j)
        mac_matrix[:, best_j] .= -1.0
    end

    final_order = vcat(initial_order, setdiff(1:n_calculated, initial_order))
    untracked_freqs[1] = untracked_freqs[1][final_order]
    untracked_damps[1] = untracked_damps[1][final_order]
    untracked_eigenvectors[1] = untracked_eigenvectors[1][:, final_order]
    return nothing
end

"""Matching cost between the roots at two speeds: displacement overlap, frequency and damping change."""
function eigenmatch_cost_matrix(Vprev, Vcurr, fprev, fcurr, dprev, dcurr,
                                n_dofs_struct::Int; α=1.0, β=0.1, γ=0.01)
    n = size(Vcurr, 2)
    dot_prod = abs.(Vprev[1:n_dofs_struct, :]' * Vcurr[1:n_dofs_struct, :])

    C = zeros(Float64, n, n)
    for i in 1:n
        for j in 1:n
            cost_mac = 1.0 - min(dot_prod[i, j], 1.0)
            freq_denom = abs(fprev[i]) + abs(fcurr[j]) + 1e-6
            cost_freq = abs(fprev[i] - fcurr[j]) / freq_denom
            damp_denom = abs(fprev[i]) + abs(dprev[i]) + 1e-6
            cost_damp = abs(dprev[i] - dcurr[j]) / damp_denom
            C[i, j] = α * cost_mac + β * cost_freq + γ * cost_damp
        end
    end
    return C
end

"""Track the roots from speed to speed with the Hungarian assignment of eigenmatch_cost_matrix."""
function mode_tracking_hungarian(controlParam::AbstractVector{<:Number},
                                 freqs_in::Vector{Vector{Float64}},
                                 damps_in::Vector{Vector{Float64}},
                                 eigvects_in::Vector{Matrix{ComplexF64}},
                                 n_dofs_struct::Int;
                                 α::Real=1.0, β::Real=0.01, γ::Real=0.01)
    @assert length(controlParam) == length(freqs_in) == length(damps_in) == length(eigvects_in)
    Nt = length(controlParam)
    if Nt < 2
        return freqs_in, damps_in, eigvects_in
    end

    freqs = deepcopy(freqs_in)
    damps = deepcopy(damps_in)
    eigenvectors = deepcopy(eigvects_in)

    for c in 2:Nt
        prev_n_modes = size(eigenvectors[c-1], 2)
        curr_n_modes = size(eigenvectors[c], 2)
        if curr_n_modes == 0 || prev_n_modes == 0
            continue
        end

        match_size = min(prev_n_modes, curr_n_modes)
        C = eigenmatch_cost_matrix(
            eigenvectors[c-1][:, 1:match_size], eigenvectors[c][:, 1:match_size],
            freqs[c-1][1:match_size], freqs[c][1:match_size],
            damps[c-1][1:match_size], damps[c][1:match_size],
            n_dofs_struct; α=α, β=β, γ=γ)

        currentOrder, _ = hungarian(C)
        if currentOrder == collect(1:match_size)
            continue
        end
        if match_size < curr_n_modes
            currentOrder = [currentOrder; setdiff(1:curr_n_modes, currentOrder)]
        end

        for i in c:Nt
            if length(freqs[i]) == length(currentOrder)
                freqs[i] = freqs[i][currentOrder]
                damps[i] = damps[i][currentOrder]
                eigenvectors[i] = eigenvectors[i][:, currentOrder]
            end
        end
    end

    return freqs, damps, eigenvectors
end

"""Propeller with the largest pylon kinetic energy in displacement vector q, and its share of the total."""
function dominant_propeller(q, M, Np)
    n = size(M, 1)
    total = real(q' * M * q)
    shares = [begin
        idx = (n - 2Np + 2p - 1):(n - 2Np + 2p)
        real(q[idx]' * M[idx, idx] * q[idx]) / total
    end for p in 1:Np]
    p = argmax(shares)
    return p, shares[p]
end

"""
    find_flutter_points(speeds, freqs, damps, eigvects, branches, M, Np)

Zero crossings of σ (from < 0 to ≥ 0) along each tracked branch, linearly interpolated
in speed, as in main_vgf_chang.jl. A crossing below 0.1 rad/s is a divergence. Each
crossing carries the dominant propeller and its pylon energy share at the first
unstable speed.
"""
function find_flutter_points(speeds, freqs, damps, eigvects, branches, M, Np)
    n = size(M, 1)
    points = NamedTuple[]
    for b in branches
        for k in 1:(length(speeds) - 1)
            g1 = damps[k][b]
            g2 = damps[k+1][b]
            (isfinite(g1) && isfinite(g2)) || continue
            if g1 < 0.0 && g2 >= 0.0
                α = -g1 / (g2 - g1)
                V = speeds[k] + α * (speeds[k+1] - speeds[k])
                ω = freqs[k][b] + α * (freqs[k+1][b] - freqs[k][b])
                propeller, share = Np > 0 ? dominant_propeller(eigvects[k+1][1:n, b], M, Np) : (0, 0.0)
                push!(points, (branch=b, V=V, frequency=ω / 2π, divergence=ω < 0.1,
                    propeller=propeller, pylonShare=share))
            end
        end
    end
    sort!(points, by=p -> p.V)
    return points
end
