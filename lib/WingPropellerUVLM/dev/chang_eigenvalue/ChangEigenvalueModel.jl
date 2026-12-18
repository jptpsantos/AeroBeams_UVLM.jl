# Eigenvalue model of the Chang wing with propellers on flexible pylons.
#
# Port of the V-g-f model in main_vgf_chang.jl (with Utilities_corrected.jl,
# corrected_structural_matrices_multi_prop_2.jl and
# state_space_aeroelastic_corrected_multi_prop.jl), written for the twin-propeller
# Chang wing:
#   - wing: 3D beam finite elements with lumped nodal inertia, 6 DOFs per node
#     [u, v, w, α, β, γ] (x spanwise, y chordwise, z vertical), clamped root;
#   - wing aerodynamics: strip theory with Peters finite-state inflow (N states per node);
#   - propellers: Rodden derivatives (Houbolt–Reed blade integrals) on a flexible pylon
#     reduced to its first bending mode in pitch θ and yaw ψ, rotor speed Ω = U/(μR).
# The global data of the original scripts are fields of `model`.
#
# Four additional changes from the original, each marked "Correction n" below:
#   1. the gyroscopic wing blocks have the sign of the propeller block: the rotor
#      tilts by α + θ in pitch and γ + ψ in yaw;
#   2. the propeller side force acts on u (DOF 1) and the lateral hub velocity is u̇,
#      entering the yaw-plane inflow as −u̇/U (it was on v, DOF 2, as +v̇/U);
#   3. the Peters inflow coupling Wo uses the nodal length of the other wing terms
#      (it used le at every node, doubling the tip node);
#   4. with machCorrection = :local, the blade lift slope uses the resultant Mach
#      number of each section, M²(1 + x²/μ²), cut off at 3/4 (Rodden and Rose; Liu Xu
#      2020, Eqs. 4.20-4.24), instead of 3/4 at every station (:fixed).
# The wing uses the same CG axes, parallel-axis shift, spatial-inertia remap
# and physical rotation β = −dw/dx as the Chang time-domain model.

using LinearAlgebra, QuadGK, SpecialFunctions

if !isdefined(@__MODULE__, :ChangAeroelastic)
    include(joinpath(@__DIR__, "..", "..", "examples", "chang_linear_aeroelastic",
        "src", "ChangAeroelastic.jl"))
end

"""Assemble the speed-independent, unconstrained Chang wing once per sweep."""
function chang_eigenvalue_wing(numberOfElements)
    settings = ChangAeroelastic.chang_isolated_wing_case_defaults()
    settings = ChangAeroelastic.override_settings(settings;
        wing=(; spanwise_panels=numberOfElements))
    config = ChangAeroelastic.load_chang_isolated_wing_configuration(settings)
    # Suppress the time-grid diagnostics of the shared parameter builder.
    parameters = redirect_stdout(devnull) do
        ChangAeroelastic.build_chang_model_parameters(config)
    end
    wing = ChangAeroelastic.assemble_structural_model(parameters)
    return parameters, wing.M_global, wing.K_global
end

"""
    create_chang_eigenvalue_model(; propellerSpanFractions, advanceRatio, machCorrection, numberOfElements, inflowStates)

Chang wing with one propeller at each spanwise fraction η of `propellerSpanFractions`
(moved to the nearest node; empty for the clean wing). `advanceRatio` J = πμ sets the
rotor speed Ω = U/(μR). `machCorrection` is `:local` or `:fixed` (Correction 4).
"""
function create_chang_eigenvalue_model(; propellerSpanFractions=[0.42, 0.83], advanceRatio=1.33,
        machCorrection=:local, numberOfElements=30, inflowStates=5)
    machCorrection in (:local, :fixed) || error("machCorrection must be :local or :fixed")

    # --- Air, section and mesh ---
    ρ = 1.225                   # kg/m³
    soundSpeed = 343.0          # m/s
    a = -0.4                    # elastic axis aft of mid-chord, semichords
    N = inflowStates            # Peters inflow states per node
    p, wingMass, wingStiffness = chang_eigenvalue_wing(numberOfElements)
    (; Ne, le, nnodes, ndof, NDOF) = p
    span, chord = p.span_length, first(p.chord)
    # Tributary lengths for the aerodynamic strips only. Structural inertia
    # has already been remapped as complete 6×6 blocks about the beam axis.
    L_node = fill(le, nnodes)
    L_node[1] = L_node[end] = le / 2

    # The wing is bare. Add each mount once, with the shared pylon reduction
    # and the signed polar inertia used by the V-g-f gyroscopic convention.
    μ = advanceRatio / pi
    propellers = map(propellerSpanFractions) do η
        (position_node=clamp(round(Int, span * η / le) + 1, 1, nnodes),
            R=p.R_prop, Nb=p.Nb_prop, Inθ=p.Inθ_prop, Inψ=p.Inψ_prop, Ix=-p.Ix_prop,
            Kθ=p.Kθ_prop, Kψ=p.Kψ_prop, ξ=p.ξ_prop, mP=p.mP_prop,
            SαP=p.SαP_prop, IαP=p.IαP_prop, SθP=p.SθP_prop, IθαP=p.IθαP_prop, μ=μ,
            SγP=p.SγP_prop, IγP=p.IγP_prop, SψP=p.SψP_prop, IψγP=p.IψγP_prop,
            La=-p.L_pylon / 2, eα=-p.L_pylon, c_prop=p.c_prop, η0_prop=0.0)
    end

    return (; ρ, soundSpeed, a, N, chord, span, Ne, le, nnodes, ndof, NDOF, L_node,
        wingMass, wingStiffness, m_node=p.m_node_vec, wingMassOriginal=sum(p.M_orig_nodes),
        propellers, machCorrection)
end

"""
    assemble_structural_matrices(model, U; applyRootBC=true)

Structural M, K, C of wing and pylons at airspeed U (the gyroscopic terms scale with
Ω = U/(μR)). DOFs: wing nodes, then [θ, ψ] of each propeller. With `applyRootBC` the
root node is removed.
"""
function assemble_structural_matrices(model, U::Real; applyRootBC::Bool=true)
    (; nnodes, ndof, NDOF, propellers) = model
    Uf = Float64(U)
    Np = length(propellers)
    TotalPropDOFs = 2 * Np

    Ms_W = model.wingMass
    Ks_W = model.wingStiffness
    Cs_W = zeros(Float64, NDOF, NDOF)

    # --- Propellers and wing-propeller coupling ---
    Ms_P = zeros(Float64, TotalPropDOFs, TotalPropDOFs)
    Cs_P = zeros(Float64, TotalPropDOFs, TotalPropDOFs)
    Ks_P = zeros(Float64, TotalPropDOFs, TotalPropDOFs)

    Bs_P = zeros(Float64, TotalPropDOFs, NDOF)  # propeller equations, wing accelerations
    Ds_P = zeros(Float64, TotalPropDOFs, NDOF)  # propeller equations, wing velocities
    Fs_W = zeros(Float64, NDOF, TotalPropDOFs)  # wing equations, propeller accelerations
    Hs_W = zeros(Float64, NDOF, TotalPropDOFs)  # wing equations, propeller velocities
    Gs_W = zeros(Float64, NDOF, NDOF)           # pylon and rotor mass on the wing node

    for (ip, prop) in enumerate(propellers)
        pos = prop.position_node
        if pos < 1 || pos > nnodes
            error("Propeller $ip has invalid position_node=$pos. Valid range is 1:$nnodes.")
        end
        R = prop.R
        Ix = prop.Ix
        Inθ = prop.Inθ
        Inψ = prop.Inψ
        Kθ = prop.Kθ
        Kψ = prop.Kψ
        ξ = prop.ξ
        if Inθ <= 0.0 || Inψ <= 0.0
            error("Propeller $ip has non-positive pitch/yaw inertia.")
        end
        if Kθ <= 0.0 || Kψ <= 0.0
            error("Propeller $ip has non-positive pitch/yaw stiffness.")
        end

        Ω = Uf == 0.0 ? 0.0 : Uf / (prop.μ * R)

        propDofs = (2 * (ip - 1) + 1):(2 * ip)
        nodeDofs = (ndof * (pos - 1) + 1):(ndof * pos)

        # Pylon pitch/yaw oscillator
        Mprop = [Inθ  0.0;
                 0.0  Inψ]
        Kprop = [Kθ   0.0;
                 0.0  Kψ]
        ωθ = sqrt(Kθ / Inθ)
        ωψ = sqrt(Kψ / Inψ)
        Cvisc = [2.0 * ξ * Inθ * ωθ   0.0;
                 0.0                   2.0 * ξ * Inψ * ωψ]
        # Gyroscopic: pitch moment −IxΩψ̇, yaw moment IxΩθ̇
        Cgyro_prop = [0.0      -Ix * Ω;
                      Ix * Ω    0.0]

        Ms_P[propDofs, propDofs] .= Mprop
        Ks_P[propDofs, propDofs] .= Kprop
        Cs_P[propDofs, propDofs] .= Cvisc + Cgyro_prop

        # Pylon and rotor mass on the wing node [u, v, w, α, β, γ]
        Glocal = zeros(Float64, 6, 6)
        Glocal[1, 1] = prop.mP
        Glocal[2, 2] = prop.mP
        Glocal[3, 3] = prop.mP
        Glocal[3, 4] = prop.SαP     # pitch/plunge
        Glocal[4, 3] = prop.SαP
        Glocal[4, 4] = prop.IαP
        Glocal[1, 6] = -prop.SγP    # yaw/spanwise
        Glocal[6, 1] = -prop.SγP
        Glocal[6, 6] = prop.IγP
        Gs_W[nodeDofs, nodeDofs] .+= Glocal

        # Mass coupling between wing and pylon DOFs
        Blocal = [0.0          0.0  prop.SθP  prop.IθαP  0.0  0.0;
                 -prop.SψP     0.0  0.0       0.0        0.0  prop.IψγP]
        Bs_P[propDofs, nodeDofs] .= Blocal
        Fs_W[nodeDofs, propDofs] .= Blocal'

        # Correction 1. The rotor tilts by α + θ in pitch and γ + ψ in yaw, so the
        # gyroscopic moments are −IxΩ(γ̇ + ψ̇) in pitch and IxΩ(α̇ + θ̇) in yaw, on the
        # pylon and on the wing node alike: the wing blocks have the sign of Cgyro_prop.
        # The original had Hlocal and Cwing_gyro with the opposite sign.
        Hlocal = [0.0       0.0;
                  0.0       0.0;
                  0.0       0.0;
                  0.0      -Ix * Ω;
                  0.0       0.0;
                  Ix * Ω    0.0]
        Hs_W[nodeDofs, propDofs] .= Hlocal
        Ds_P[propDofs, nodeDofs] .= -Hlocal'

        Cwing_gyro = [0.0  0.0  0.0  0.0      0.0   0.0;
                      0.0  0.0  0.0  0.0      0.0   0.0;
                      0.0  0.0  0.0  0.0      0.0   0.0;
                      0.0  0.0  0.0  0.0      0.0  -Ix * Ω;
                      0.0  0.0  0.0  0.0      0.0   0.0;
                      0.0  0.0  0.0  Ix * Ω   0.0   0.0]
        Cs_W[nodeDofs, nodeDofs] .+= Cwing_gyro
    end

    M_struct = [Ms_W + Gs_W   Fs_W;
                Bs_P          Ms_P]
    C_struct = [Cs_W   Hs_W;
                Ds_P   Cs_P]
    K_struct = [Ks_W                                  zeros(Float64, NDOF, TotalPropDOFs);
                zeros(Float64, TotalPropDOFs, NDOF)  Ks_P]

    # M and K are symmetric; C is not symmetrized (gyroscopic part).
    M_struct .= 0.5 .* (M_struct .+ M_struct')
    K_struct .= 0.5 .* (K_struct .+ K_struct')

    if applyRootBC
        free = (ndof + 1):size(M_struct, 1)
        return M_struct[free, free], K_struct[free, free], C_struct[free, free]
    else
        return M_struct, K_struct, C_struct
    end
end

"""Print the symmetry and definiteness of the root-clamped M and K; stop if either is not positive definite."""
function check_structural_matrices(M, K)
    relativeMSymmetry = norm(M - M') / max(norm(M), eps(Float64))
    relativeKSymmetry = norm(K - K') / max(norm(K), eps(Float64))
    λM_min = minimum(eigvals(Symmetric(M)))
    λK_min = minimum(eigvals(Symmetric(K)))
    println("Structural matrices: symmetry error M $(relativeMSymmetry), K $(relativeKSymmetry); ",
        "minimum eigenvalue M $(λM_min), K $(λK_min)")
    λM_min > 0.0 || error("Structural mass matrix is not positive definite.")
    λK_min > 0.0 || error("Structural stiffness matrix is not positive definite after root clamping.")
end

"""
    state_space(model, U)

First-order aeroelastic state matrix Z at airspeed U > 0, states [q; q̇; λ] with q the
root-clamped structural DOFs and λ the Peters inflow states of the free nodes.
"""
function state_space(model, U)
    (; ρ, soundSpeed, a, N, chord, nnodes, ndof, NDOF, L_node, propellers, machCorrection) = model
    U > 0.0 || error("state_space needs U > 0: the aerodynamic terms contain 1/U. Use assemble_structural_matrices at U = 0.")
    Np = length(propellers)
    TotalPropDOFs = 2 * Np

    M_struct_full, K_struct_full, C_struct_full = assemble_structural_matrices(model, U; applyRootBC=false)

    Mach = U / soundSpeed

    # --- Wing strip aerodynamics (non-circulatory and quasi-steady terms) ---
    Ka_W = zeros(Float64, NDOF, NDOF)
    Ma_W = zeros(Float64, NDOF, NDOF)
    Ca_W = zeros(Float64, NDOF, NDOF)

    for i in 1:nnodes
        sc = chord / 2.0
        L_eff = L_node[i]

        ma_W = L_eff * [0 0 0 0 0 0;
                        0 0 0 0 0 0;
                        0 0 -pi*ρ*sc^2 pi*ρ*sc^3*a 0 0;
                        0 0 pi*ρ*sc^3*a -pi*ρ*sc^4*(1/8+a^2) 0 0;
                        0 0 0 0 0 0;
                        0 0 0 0 0 0]

        ca_W = L_eff * [0 0 0 0 0 0;
                        0 0 0 0 0 0;
                        0 0 -2*pi*ρ*U*sc -pi*ρ*sc^2*U - 2*pi*ρ*U*sc^2*(1/2-a) 0 0;
                        0 0 2*pi*ρ*U*sc^2*(1/2+a) -pi*ρ*sc^3*U*(1/2-a) + 2*pi*ρ*U*sc^3*(1/4-a^2) 0 0;
                        0 0 0 0 0 0;
                        0 0 0 0 0 0]

        ka_W = L_eff * [0 0 0 0 0 0;
                        0 0 0 0 0 0;
                        0 0 0 -2*pi*ρ*U^2*sc 0 0;
                        0 0 0 2*pi*ρ*U^2*sc^2*(1/2+a) 0 0;
                        0 0 0 0 0 0;
                        0 0 0 0 0 0]

        idx = (ndof * (i - 1) + 1):(ndof * i)
        Ma_W[idx, idx] .+= ma_W
        Ca_W[idx, idx] .+= ca_W
        Ka_W[idx, idx] .+= ka_W
    end

    # --- Peters finite-state inflow ---
    D_pet = zeros(Float64, N, N)
    D_pet[1, 2] = -1/2
    D_pet[end, end-1] = 1/(2*N)
    for n in 2:N-1
        D_pet[n, n+1] = -1/(2*n)
        D_pet[n, n-1] =  1/(2*n)
    end

    b_pet = zeros(Float64, N, 1)
    for n in 1:N-1
        b_pet[n] = (-1)^(n-1) * factorial(N+n-1) / factorial(N-n-1) / (factorial(n))^2
    end
    b_pet[N] = (-1)^(N+1)

    c_pet = zeros(Float64, N, 1)
    for n in 1:N
        c_pet[n] = 2/n
    end

    d_pet = zeros(Float64, N, 1)
    d_pet[1] = 1/2

    Ae = D_pet + d_pet*b_pet' + c_pet*d_pet' + 0.5*c_pet*b_pet'

    A_aero = zeros(Float64, N*nnodes, N*nnodes)
    Wo = zeros(Float64, NDOF, N*nnodes)
    W1 = zeros(Float64, N*nnodes, N*nnodes)
    W2 = zeros(Float64, N*nnodes, NDOF)
    W3 = zeros(Float64, N*nnodes, NDOF)

    for i in 1:nnodes
        sc = chord / 2.0
        Woe = zeros(Float64, ndof, N)
        W1e = (-U) * Matrix{Float64}(I, N, N)
        W2e = zeros(Float64, N, ndof)
        W3e = zeros(Float64, N, ndof)

        for j in 1:N
            # Correction 3: nodal length L_node, as the other wing terms (was le at every node)
            Woe[3, j] = L_node[i] * 2*pi*ρ*U * (0.5*b_pet[j]) * sc
            Woe[4, j] = -L_node[i] * 2*pi*ρ*U * (0.5+a) * (0.5*b_pet[j]) * sc^2
            W2e[j, 3] = c_pet[j]
            W2e[j, 4] = (0.5-a) * c_pet[j] * sc
            W3e[j, 4] = U * c_pet[j]
        end

        aeroIdx = (N * (i - 1) + 1):(N * i)
        nodeIdx = (ndof * (i - 1) + 1):(ndof * i)

        A_aero[aeroIdx, aeroIdx] .+= Ae
        Wo[nodeIdx, aeroIdx] .+= Woe
        W1[aeroIdx, aeroIdx] .+= W1e / sc
        W2[aeroIdx, nodeIdx] .+= W2e
        W3[aeroIdx, nodeIdx] .+= W3e
    end

    # --- Propeller aerodynamic derivatives (structural terms are in the matrices above) ---
    Ca_P = zeros(Float64, TotalPropDOFs, TotalPropDOFs)
    Ka_P = zeros(Float64, TotalPropDOFs, TotalPropDOFs)

    Ba_P = zeros(Float64, TotalPropDOFs, NDOF)
    Da_P = zeros(Float64, TotalPropDOFs, NDOF)
    Fa_P = zeros(Float64, TotalPropDOFs, NDOF)

    P1 = zeros(Float64, NDOF, TotalPropDOFs)
    P2 = zeros(Float64, NDOF, NDOF)
    P3 = zeros(Float64, NDOF, TotalPropDOFs)
    P4 = zeros(Float64, NDOF, NDOF)
    P5 = zeros(Float64, NDOF, TotalPropDOFs)
    P6 = zeros(Float64, NDOF, NDOF)

    for (ip, prop) in enumerate(propellers)
        pos = prop.position_node
        R = prop.R
        Ω = U / (prop.μ * R)
        Nb = prop.Nb
        μ = prop.μ
        cprop = prop.c_prop
        η0 = prop.η0_prop

        eθ = prop.La
        eψ = prop.La
        eα = prop.eα

        propDofs = (2 * (ip - 1) + 1):(2 * ip)
        nodeDofs = (ndof * (pos - 1) + 1):(ndof * pos)

        k_red = cprop / (2 * R * sqrt((3/4)^2 + μ^2))
        Ck = hankelh2(1, k_red) / (hankelh2(1, k_red) + im*hankelh2(0, k_red))
        Gk = imag(Ck)
        Fk = real(Ck)

        A_P = R * (1 - η0^2) / (cprop * (1 - η0))
        # Correction 4: Prandtl–Glauert and compressible aspect-ratio factor with the
        # resultant Mach number of the section x = r/R, M_r² = M²(1 + x²/μ²) = (V² + Ω²r²)/a²,
        # set to 3/4 where it exceeds 3/4 (lift-slope cut-off a_m = 4π of Rodden and Rose;
        # Liu Xu 2020, Eqs. 4.20-4.24) (:local). The original used M_r² = 3/4 at every
        # station (:fixed).
        machSquared(x) = machCorrection == :local ? min(Mach^2 * (1 + x^2 / μ^2), 0.75) : 0.75
        comp_factor(x) = 2 + A_P * sqrt(1 - machSquared(x))

        int1_func(x) = μ^2 / (sqrt(μ^2 + x^2) * comp_factor(x))
        int2_func(x) = μ * x^2 / (sqrt(μ^2 + x^2) * comp_factor(x))
        int3_func(x) = x^4 / (sqrt(μ^2 + x^2) * comp_factor(x))

        int1_NI, _ = quadgk(int1_func, η0, 1.0)
        int2_NI, _ = quadgk(int2_func, η0, 1.0)
        int3_NI, _ = quadgk(int3_func, η0, 1.0)

        I1 = Nb/4 * Fk * A_P * int1_NI
        I2 = Nb/4 * Fk * A_P * int2_NI
        I3 = Nb/4 * Fk * A_P * int3_NI
        J1 = Nb/4 * Gk * A_P * int1_NI
        J2 = Nb/4 * Gk * A_P * int2_NI
        J3 = Nb/4 * Gk * A_P * int3_NI

        # Rodden derivatives
        Czθ = -(4 * Ω * cprop / U) * I1
        Cmθ = -(2 * Ω * cprop / U) * J2
        Cyθ = -(4 * Ω * cprop / U) * J1
        Cnθ = -(2 * Ω * cprop / U) * I2
        Czq =  (4 * Ω * cprop / U) * J2
        Cmq = -(2 * Ω * cprop / U) * I3
        Cyq = -(4 * Ω * cprop / U) * I2
        Cnq =  (2 * Ω * cprop / U) * J3

        Czψ =  Cyθ
        Cmψ = -Cnθ
        Cyψ = -Czθ
        Cnψ =  Cmθ
        Czr =  Cyq
        Cmr = -Cnq
        Cyr = -Czq
        Cnr =  Cmq

        k1 = 0.5 * ρ * U^2 * pi * R^2
        k2 =       ρ * U^2 * pi * R^3

        # Correction 2. The yaw plane of the rotor contains the span: the side force Y
        # acts on u (row 1) and its yaw moment about the elastic axis is −eα·Y (row 6),
        # which the original already had. The lateral hub velocity is u̇, entering the
        # yaw-plane inflow angle as ψ − u̇/U: the wing-velocity and -acceleration columns
        # of ψ move from v (column 2, +v̇/U) to u (column 1, −u̇/U). The original had
        # rows and columns 2.

        # Wing stiffness from wing motion: P6
        P6_local = zeros(Float64, ndof, ndof)
        P6_local[3, 4] = k1*Czθ
        P6_local[4, 4] = k2*Cmθ + eα*k1*Czθ
        P6_local[1, 4] = k1*Cyθ
        P6_local[6, 4] = k2*Cnθ - eα*k1*Cyθ
        P6_local[1, 6] = k1*Cyψ
        P6_local[6, 6] = k2*Cnψ - eα*k1*Cyψ
        P6_local[3, 6] = k1*Czψ
        P6_local[4, 6] = k2*Cmψ + eα*k1*Czψ
        P6[nodeDofs, nodeDofs] .+= P6_local

        # Wing stiffness from propeller motion: P5
        P5_local = zeros(Float64, ndof, 2)
        P5_local[3, 1] = k1*Czθ
        P5_local[3, 2] = k1*Czψ
        P5_local[4, 1] = k2*Cmθ + eα*k1*Czθ
        P5_local[4, 2] = k2*Cmψ + eα*k1*Czψ
        P5_local[1, 1] = k1*Cyθ
        P5_local[1, 2] = k1*Cyψ
        P5_local[6, 1] = k2*Cnθ - eα*k1*Cyθ
        P5_local[6, 2] = k2*Cnψ - eα*k1*Cyψ
        P5[nodeDofs, propDofs] .+= P5_local

        # Propeller stiffness from wing motion: Fa_P
        Fa_p_local = zeros(Float64, 2, ndof)
        Fa_p_local[1, 4] = k2*Cmθ + eθ*k1*Czθ
        Fa_p_local[1, 6] = k2*Cmψ + eθ*k1*Czψ
        Fa_p_local[2, 4] = k2*Cnθ - eψ*k1*Cyθ
        Fa_p_local[2, 6] = k2*Cnψ - eψ*k1*Cyψ
        Fa_P[propDofs, nodeDofs] .+= Fa_p_local

        # Wing damping from wing motion: P4
        P4_local = zeros(Float64, ndof, ndof)
        P4_local[3, 3] = k1*Czθ/U
        P4_local[4, 3] = k2*Cmθ/U + eα*k1*Czθ/U
        P4_local[1, 3] = k1*Cyθ/U
        P4_local[6, 3] = k2*Cnθ/U - eα*k1*Cyθ/U

        P4_local[3, 4] = k1*Czθ*eα/U + k1*Czq*R/U
        P4_local[4, 4] = k2*Cmθ*eα/U + k2*Cmq*R/U + eα*(k1*Czθ*eα/U + k1*Czq*R/U)
        P4_local[1, 4] = k1*Cyθ*eα/U + k1*Cyq*R/U
        P4_local[6, 4] = k2*Cnθ*eα/U + k2*Cnq*R/U - eα*(k1*Cyθ*eα/U + k1*Cyq*R/U)

        P4_local[1, 1] = -(k1*Cyψ/U)
        P4_local[6, 1] = -(k2*Cnψ/U - eα*k1*Cyψ/U)
        P4_local[3, 1] = -(k1*Czψ/U)
        P4_local[4, 1] = -(k2*Cmψ/U + eα*k1*Czψ/U)

        P4_local[1, 6] = k1*Cyψ*eα/U + k1*Cyr*R/U
        P4_local[6, 6] = k2*Cnψ*eα/U + k2*Cnr*R/U - eα*(k1*Cyψ*eα/U + k1*Cyr*R/U)
        P4_local[3, 6] = k1*Czψ*eα/U + k1*Czr*R/U
        P4_local[4, 6] = k2*Cmψ*eα/U + k2*Cmr*R/U + eα*(k1*Czψ*eα/U + k1*Czr*R/U)
        P4[nodeDofs, nodeDofs] .+= P4_local

        # Wing damping from propeller motion: P3
        P3_local = zeros(Float64, ndof, 2)
        P3_local[3, 1] = k1*Czθ*eθ/U + k1*Czq*R/U
        P3_local[4, 1] = k2*Cmθ*eθ/U + k2*Cmq*R/U + eα*(k1*Czθ*eθ/U + k1*Czq*R/U)
        P3_local[1, 1] = k1*Cyθ*eθ/U + k1*Cyq*R/U
        P3_local[6, 1] = k2*Cnθ*eθ/U + k2*Cnq*R/U - eα*(k1*Cyθ*eθ/U + k1*Cyq*R/U)

        P3_local[3, 2] = k1*Czψ*eψ/U + k1*Czr*R/U
        P3_local[4, 2] = k2*Cmψ*eψ/U + k2*Cmr*R/U + eα*(k1*Czψ*eψ/U + k1*Czr*R/U)
        P3_local[1, 2] = k1*Cyψ*eψ/U + k1*Cyr*R/U
        P3_local[6, 2] = k2*Cnψ*eψ/U + k2*Cnr*R/U - eα*(k1*Cyψ*eψ/U + k1*Cyr*R/U)
        P3[nodeDofs, propDofs] .+= P3_local

        # Propeller damping from wing motion: Da_P
        Da_p_local = zeros(Float64, 2, ndof)
        Da_p_local[1, 3] = k2*Cmθ/U + eθ*k1*Czθ/U
        Da_p_local[2, 3] = k2*Cnθ/U - eψ*k1*Cyθ/U

        Da_p_local[1, 4] = k2*Cmθ*eα/U + k2*Cmq*R/U + eθ*(k1*Czθ*eα/U + k1*Czq*R/U)
        Da_p_local[2, 4] = k2*Cnθ*eα/U + k2*Cnq*R/U - eψ*(k1*Cyθ*eα/U + k1*Cyq*R/U)

        Da_p_local[1, 1] = -(k2*Cmψ/U + eθ*k1*Czψ/U)
        Da_p_local[2, 1] = -(k2*Cnψ/U - eψ*k1*Cyψ/U)

        Da_p_local[1, 6] = k2*Cmψ*eα/U + k2*Cmr*R/U + eθ*(k1*Czψ*eα/U + k1*Czr*R/U)
        Da_p_local[2, 6] = k2*Cnψ*eα/U + k2*Cnr*R/U - eψ*(k1*Cyψ*eα/U + k1*Cyr*R/U)
        Da_P[propDofs, nodeDofs] .+= Da_p_local

        # Wing apparent mass from wing motion: P2
        P2_local = zeros(Float64, ndof, ndof)
        P2_local[3, 3] = k1*Czq*R/U^2
        P2_local[4, 3] = k2*Cmq*R/U^2 + eα*k1*Czq*R/U^2
        P2_local[1, 3] = k1*Cyq*R/U^2
        P2_local[6, 3] = k2*Cnq*R/U^2 - eα*k1*Cyq*R/U^2

        P2_local[3, 4] = k1*Czq*R*eα/U^2
        P2_local[4, 4] = k2*Cmq*R*eα/U^2 + eα*k1*Czq*R*eα/U^2
        P2_local[1, 4] = k1*Cyq*R*eα/U^2
        P2_local[6, 4] = k2*Cnq*R*eα/U^2 - eα*k1*Cyq*R*eα/U^2

        P2_local[1, 1] = -(k1*Cyr*R/U^2)
        P2_local[6, 1] = -(k2*Cnr*R/U^2 - eα*k1*Cyr*R/U^2)
        P2_local[3, 1] = -(k1*Czr*R/U^2)
        P2_local[4, 1] = -(k2*Cmr*R/U^2 + eα*k1*Czr*R/U^2)

        P2_local[1, 6] = k1*Cyr*R*eα/U^2
        P2_local[6, 6] = k2*Cnr*R*eα/U^2 - eα*k1*Cyr*R*eα/U^2
        P2_local[3, 6] = k1*Czr*R*eα/U^2
        P2_local[4, 6] = k2*Cmr*R*eα/U^2 + eα*k1*Czr*R*eα/U^2
        P2[nodeDofs, nodeDofs] .+= P2_local

        # Wing apparent mass from propeller motion: P1
        P1_local = zeros(Float64, ndof, 2)
        P1_local[3, 1] = k1*Czq*R*eθ/U^2
        P1_local[4, 1] = k2*Cmq*R*eθ/U^2 + eα*k1*Czq*R*eθ/U^2
        P1_local[1, 1] = k1*Cyq*R*eθ/U^2
        P1_local[6, 1] = k2*Cnq*R*eθ/U^2 - eα*k1*Cyq*R*eθ/U^2

        P1_local[3, 2] = k1*Czr*R*eψ/U^2
        P1_local[4, 2] = k2*Cmr*R*eψ/U^2 + eα*k1*Czr*R*eψ/U^2
        P1_local[1, 2] = k1*Cyr*R*eψ/U^2
        P1_local[6, 2] = k2*Cnr*R*eψ/U^2 - eα*k1*Cyr*R*eψ/U^2
        P1[nodeDofs, propDofs] .+= P1_local

        # Propeller apparent mass from wing motion: Ba_P
        Ba_p_local = zeros(Float64, 2, ndof)
        Ba_p_local[1, 3] = k2*Cmq*R/U^2 + eθ*k1*Czq*R/U^2
        Ba_p_local[2, 3] = k2*Cnq*R/U^2 - eψ*k1*Cyq*R/U^2

        Ba_p_local[1, 4] = k2*Cmq*R*eα/U^2 + eθ*k1*Czq*R*eα/U^2
        Ba_p_local[2, 4] = k2*Cnq*R*eα/U^2 - eψ*k1*Cyq*R*eα/U^2

        Ba_p_local[1, 1] = -(k2*Cmr*R/U^2 + eθ*k1*Czr*R/U^2)
        Ba_p_local[2, 1] = -(k2*Cnr*R/U^2 - eψ*k1*Cyr*R/U^2)

        Ba_p_local[1, 6] = k2*Cmr*R*eα/U^2 + eθ*k1*Czr*R*eα/U^2
        Ba_p_local[2, 6] = k2*Cnr*R*eα/U^2 - eψ*k1*Cyr*R*eα/U^2
        Ba_P[propDofs, nodeDofs] .+= Ba_p_local

        # Propeller aerodynamic stiffness and damping in pylon pitch/yaw
        Ka_p_local = [k2*Cmθ + eθ*k1*Czθ   k2*Cmψ + eθ*k1*Czψ;
                      k2*Cnθ - eψ*k1*Cyθ   k2*Cnψ - eψ*k1*Cyψ]

        Ca_p_local = [k2*Cmθ*eθ/U + k2*Cmq*R/U + eθ*k1*Czθ*eθ/U + eθ*k1*Czq*R/U       k2*Cmψ*eψ/U + k2*Cmr*R/U + eθ*k1*Czψ*eψ/U + eθ*k1*Czr*R/U;
                      k2*Cnθ*eθ/U + k2*Cnq*R/U - eψ*k1*Cyθ*eθ/U - eψ*k1*Cyq*R/U       k2*Cnψ*eψ/U + k2*Cnr*R/U - eψ*k1*Cyψ*eψ/U - eψ*k1*Cyr*R/U]

        Ka_P[propDofs, propDofs] .+= Ka_p_local
        Ca_P[propDofs, propDofs] .+= Ca_p_local
    end

    # --- Global aeroelastic matrices ---
    Z_pp = zeros(Float64, TotalPropDOFs, TotalPropDOFs)

    M_aero_full = [-Ma_W - P2     -P1;
                   -Ba_P           Z_pp]
    C_aero_full = [-Ca_W - P4     -P3;
                   -Da_P          -Ca_P]
    K_aero_full = [-Ka_W - P6     -P5;
                   -Fa_P          -Ka_P]

    M_full = M_struct_full + M_aero_full
    C_full = C_struct_full + C_aero_full
    K_full = K_struct_full + K_aero_full

    So_aero = [Wo; zeros(Float64, TotalPropDOFs, N*nnodes)]
    S2_aero = [W2 zeros(Float64, N*nnodes, TotalPropDOFs)]
    S3_aero = [W3 zeros(Float64, N*nnodes, TotalPropDOFs)]

    # Clamped root: remove the root node and its inflow states
    ndofs_struc_bc = NDOF - ndof + TotalPropDOFs
    ndofs_aero_bc = N*nnodes - N

    str_free = (ndof + 1):size(M_full, 1)
    aero_free = (N + 1):(N*nnodes)

    M_bc = M_full[str_free, str_free]
    C_bc = C_full[str_free, str_free]
    K_bc = K_full[str_free, str_free]

    So_bc = So_aero[str_free, aero_free]
    S2_bc = S2_aero[aero_free, str_free]
    S3_bc = S3_aero[aero_free, str_free]
    A_bc = A_aero[aero_free, aero_free]
    W1_bc = W1[aero_free, aero_free]

    MK = M_bc \ K_bc
    MC = M_bc \ C_bc
    MS = M_bc \ So_bc

    Z = [zeros(Float64, ndofs_struc_bc, ndofs_struc_bc)   Matrix{Float64}(I, ndofs_struc_bc, ndofs_struc_bc)   zeros(Float64, ndofs_struc_bc, ndofs_aero_bc);
         -MK                                               -MC                                                MS;
         -(A_bc \ (S2_bc * MK))                            A_bc \ (S3_bc - S2_bc * MC)                       A_bc \ (W1_bc + S2_bc * MS)]

    return Z
end
