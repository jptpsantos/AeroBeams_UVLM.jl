# Shared helpers for the support/load verification scripts (no UVLM time marching).
#
#   support_config        small case for one support formulation
#   set_spin_scale!       rebuild the rotor components with a scaled spin momentum
#   linear_support_model  linear wing (Chang matrices) + rotor component blocks, Chang S axes
#   static_solve!         nonlinear static AeroBeams + component solve for given loads
#   dry_response!         nonlinear dry time march (no aerodynamics) with a pitch pulse
#   matrix_pencil         modal identification of free-decay signals

using LinearAlgebra
if !isdefined(@__MODULE__,:NonlinearWingPropeller)
    include(joinpath(@__DIR__,"..","src","NonlinearWingPropeller.jl"))
end
using .NonlinearWingPropeller
const CA = NonlinearWingPropeller

"""Small case (coarse UVLM, 20 structural wing elements) for one support formulation."""
function support_config(support; end_time_s=0.002,time_step_s=nothing)
    c = reference_parameters(:chang)
    return merge(
        c,
        (wing=merge(c.wing,(spanwise_panels=20,chordwise_panels=2)),
            propeller=merge(c.propeller,(radial_panels=2,chordwise_panels=2)),
            simulation=merge(c.simulation,(end_time_s=end_time_s,interaction_on=true)),
            wake=merge(c.wake,(maximum_rows_wing=4,maximum_rows_propeller=4)),
            solver=merge(c.solver,(; support,time_step_s,progress_frequency=10^9)),
            excitation=merge(c.excitation,(impulse_magnitude_nm=0.0,)),
            initialization=merge(c.initialization,(mode=:unloaded,)),
            output=merge(c.output,(write_results=false,plot_results=false)))
    )
end

"""Replace every rotor component by the same component with spin momentum scaled by s."""
function set_spin_scale!(cp,s)
    support = cp.config.solver.support
    for i in eachindex(cp.rotors)
        if support == :reduced
            cp.rotors[i] = ReducedRotor(cp.reference,i; spin_scale=s)
        elseif support == :rigid_pylon
            cp.rotors[i] = rigid_pylon_rotor(cp.reference,i,cp.config.rigid_pylon; spin_scale=s)
        else
            q = cp.config.pylon
            cp.rotors[i] = TipRotor(cp.reference,i,cp.wing.pylon_tip_nodes[i];
                transverse_inertia=q.rotor_transverse_inertia,inertia_tensor=q.rotor_inertia_tensor,
                rotor_mass=q.rotor_mass,spin_inertia=q.spin_inertia,spin_scale=s)
        end
    end
    return cp
end

const R_U_S = [0.0 1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 -1.0]

"""Linear M, G (gyro + damping), K on Chang's free wing DOFs + 2 per rotor (S axes)."""
function linear_support_model(cp)
    s,p = cp.reference.structural,cp.reference.parameters
    NDOF,ndof = size(s.K_wing,1),p.ndof
    n = NDOF + 2length(cp.rotors)
    M,G,K = zeros(n,n),zeros(n,n),zeros(n,n)
    M[1:NDOF,1:NDOF] .= s.M_wing
    K[1:NDOF,1:NDOF] .= s.K_wing
    Q = zeros(8,8)
    Q[1:3,1:3] .= R_U_S
    Q[4:6,4:6] .= R_U_S
    Q[7:8,7:8] .= Matrix{Float64}(I,2,2)
    for (i,rotor) in enumerate(cp.rotors)
        node = rotor.attachment_node
        dofs = vcat(ndof*(node-1) .+ (1:6),NDOF .+ (2i-1:2i))
        linear = CA.rotor_linear_matrices(rotor)
        M[dofs,dofs] .+= Q' * linear.M * Q
        G[dofs,dofs] .+= Q' * (linear.G + linear.D) * Q
        K[dofs,dofs] .+= Q' * linear.K * Q
    end
    free = (ndof+1):n
    return (; M=M[free,free],G=G[free,free],K=K[free,free],NDOF,ndof)
end

"""Undamped natural frequencies [Hz] (positive imaginary parts) of M q'' + G q' + K q = 0."""
function linear_frequencies(model)
    n = size(model.M,1)
    A = [zeros(n,n) Matrix{Float64}(I,n,n); -(model.M \ model.K) -(model.M \ model.G)]
    return sort(imag.(filter(λ -> imag(λ) > 1e-6,eigvals(A)))) ./ (2pi)
end

"""Static nonlinear solve of the wing + support components under fixed loads."""
function static_solve!(cp,wing_loads,rotor_loads)
    problem = cp.wing.problem
    oldDt = problem.time.state.Δt
    problem.time.state.Δt = Inf
    CA._zero_element_rates!(problem)
    z = vcat(problem.systemArrays.x,cp.eta)
    try
        solved = CA._solve_mechanics!(cp,z,wing_loads,rotor_loads,cp.node_history,
            cp.eta,cp.eta_velocity,cp.eta_acceleration,Inf; static=true)
        problem.systemArrays.x .= solved.z[1:length(problem.systemArrays.x)]
        CA.AB.update_states!(problem)
        cp.eta .= solved.z[length(problem.systemArrays.x)+1:end]
    finally
        problem.time.state.Δt = oldDt
    end
    return cp
end

"""Small rotation vector of a rotation matrix."""
rotation_vector(R) = [R[3,2] - R[2,3],R[1,3] - R[3,1],R[2,1] - R[1,2]] ./ 2

"""Wing node displacements and rotation vectors (U axes) relative to the undeformed wing."""
function wing_node_deflections(cp)
    q = CA.wing_node_parameters(cp.wing.problem)
    nodes = 1:cp.wing.wing_node_count
    rotations = hcat((rotation_vector(CA.AB.rotation_tensor_WM(q.p[:,n])) for n in nodes)...)
    return (; u=q.u[:,nodes],theta=rotations)
end

"""Pitch/yaw angles of each rotor: relative coordinates, or beam-pylon hub axis angles."""
function support_angles(cp)
    cp.config.solver.support == :beam_pylon || return copy(cp.eta)
    hubs = CA.pylon_hub_poses(cp.wing.problem,cp.wing.pylon_tip_nodes)
    angles = Float64[]
    for R in hubs.rotations
        axis = R * [1.0,0.0,0.0]
        append!(angles,[atan(-axis[3],axis[1]),atan(-axis[2],axis[1])])
    end
    return angles
end

"""Nonlinear dry time march (no aerodynamic loads) with a sin^2 pitch pulse on rotor 1.

Same per-step mechanics as solve!(::NonlinearWingPropellerProblem) (AeroBeams beam + augmented
component Newton), without UVLM. Returns pitch/yaw, tip heave and tip twist.
"""
function dry_response!(cp; pulse_nm=20.0,pulse_start_s=0.005,pulse_duration_s=0.02)
    problem = cp.wing.problem
    nx = length(problem.systemArrays.x)
    count = length(cp.time)
    tip = cp.wing.wing_node_count
    beam = cp.config.solver.support == :beam_pylon
    angles = zeros(2length(cp.rotors),count)
    heave,twist = zeros(count),zeros(count)
    for index = 2:count
        dt = cp.time[index] - cp.time[index-1]
        eta_n,velocity_n,acceleration_n = copy(cp.eta),copy(cp.eta_velocity),copy(cp.eta_acceleration)
        history = cp.node_history
        CA.AB.update_time_state!(problem,index)
        CA.AB.update_equivalent_states_rates!(problem)
        z = vcat(problem.systemArrays.x,eta_n .+ dt .* velocity_n .+ 0.5dt^2 .* acceleration_n)
        wing_loads = zeros(6,cp.wing.node_count)
        rotor_loads = zeros(length(cp.eta))
        phase = (cp.time[index] - pulse_start_s) / pulse_duration_s
        if 0 < phase < 1
            pulse = pulse_nm * sinpi(phase)^2
            if beam
                hubs = CA.pylon_hub_poses(problem,cp.wing.pylon_tip_nodes)
                wing_loads[4:6,cp.wing.pylon_tip_nodes[1]] .+= pulse .* hubs.rotations[1][:,2]
            else
                rotor_loads[1] += pulse
            end
        end
        solved = CA._solve_mechanics!(cp,z,wing_loads,rotor_loads,history,
            eta_n,velocity_n,acceleration_n,dt)
        problem.systemArrays.x .= solved.z[1:nx]
        CA.AB.update_states!(problem)
        cp.eta .= solved.z[nx+1:end]
        rates = CA._newmark_rates(cp.eta,eta_n,velocity_n,acceleration_n,dt)
        cp.eta_velocity .= rates.velocity
        cp.eta_acceleration .= rates.acceleration
        q = CA.wing_node_parameters(problem)
        ur = CA._newmark_rates(q.u,history.u,history.udot,history.uddot,dt)
        pr = CA._newmark_rates(q.p,history.p,history.pdot,history.pddot,dt)
        cp.node_history = (; u=copy(q.u),p=copy(q.p),udot=ur.velocity,pdot=pr.velocity,
            uddot=ur.acceleration,pddot=pr.acceleration)
        angles[:,index] .= support_angles(cp)
        heave[index] = q.u[3,tip]
        twist[index] = rotation_vector(CA.AB.rotation_tensor_WM(q.p[:,tip]))[2]
    end
    return (; time=copy(cp.time),pitch=angles[1,:],yaw=angles[2,:],heave,twist)
end

"""Matrix-pencil identification of decaying sinusoids in several channels.

Returns frequencies [Hz], damping ratios and per-channel amplitudes of the
positive-frequency modes, sorted by frequency.
"""
function matrix_pencil(channels,dt; relative_threshold=1e-7,maximum_order=40)
    N = length(first(channels))
    L = N ÷ 3
    blocks = [hcat((y[k:k+L] for k = 1:N-L)...)' for y in channels]
    Y = vcat((b ./ max(norm(b),eps()) for b in blocks)...)
    F = svd(Y)
    order = min(maximum_order,count(>(relative_threshold * F.S[1]),F.S))
    V = F.V[:,1:order]
    z = eigvals(pinv(V[1:L,:]) * V[2:L+1,:])
    # Amplitudes by least squares on the original channels.
    n = 0:N-1
    basis = [zk^k for k in n,zk in z]
    amplitudes = [abs.(basis \ y) for y in channels]
    λ = log.(complex(z)) ./ dt
    keep = findall(x -> imag(x) > 2pi * 0.5,λ)
    frequencies = imag.(λ[keep]) ./ (2pi)
    damping = -real.(λ[keep]) ./ abs.(λ[keep])
    channelAmplitudes = [2 .* a[keep] for a in amplitudes]
    perm = sortperm(frequencies)
    return (; frequencies=frequencies[perm],damping=damping[perm],
        amplitudes=[a[perm] for a in channelAmplitudes])
end

"""Frequency [Hz] the trapezoidal/Newmark(1/2,1/4) rule gives to a continuous frequency f."""
trapezoidal_frequency(f,dt) = atan(pi * f * dt) / (pi * dt)

"""Linear Newmark(1/2,1/4) response of M q'' + G q' + K q = f(t) from rest (same rule as the march)."""
function linear_response(model,time,load)
    n = size(model.M,1)
    q,v,a = zeros(n),zeros(n),zeros(n)
    history = zeros(n,length(time))
    for k = 2:length(time)
        dt = time[k] - time[k-1]
        S = model.M .* (4 / dt^2) .+ model.G .* (2 / dt) .+ model.K
        rhs = load(time[k]) .+ model.M * (4 / dt^2 .* q .+ 4 / dt .* v .+ a) .+
              model.G * (2 / dt .* q .+ v)
        qn = S \ rhs
        vn = 2 / dt .* (qn .- q) .- v
        a = 4 / dt^2 .* (qn .- q) .- 4 / dt .* v .- a
        q,v = qn,vn
        history[:,k] .= q
    end
    return history
end
