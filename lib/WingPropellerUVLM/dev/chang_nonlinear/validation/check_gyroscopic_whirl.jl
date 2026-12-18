# Gyroscopic pitch/yaw coupling and whirl modes of the three supports, without aerodynamics.
#
#   1. Rigid pylon (Bohnisch mount): mass blocks from first principles and
#      from bohnisch_case.jl, and rigid hub kinematics about the pivot.
#   2. Dry nonlinear responses to a pitch pulse with spin scaled by +1, 0, -1:
#        spin 0  -> no yaw (pitch and yaw decouple without H),
#        spin -1 -> the same pitch and the mirrored yaw.
#   3. Matrix-pencil modal identification of the dry responses compared with the
#      linear Chang model (wing + support blocks), including the gyroscopic
#      frequency split between spin on and off. The beam pylon has no linear
#      Chang counterpart; its whirl frequencies are reported against the
#      reduced support.
using Test,LinearAlgebra

# true: reuse the dry responses saved by the previous run (output/dry_responses.jls)
reuseDryResponses = false

include(joinpath(@__DIR__,"..","..","..","examples","nonlinear_wing_propeller","validation","support_tools.jl"))

const DRY_DT = 1e-3
const DRY_DURATION = 1.5
const FIT_START = 0.03
const SPIN_SCALES = (1.0,0.0,-1.0)

skew3(a) = [0.0 -a[3] a[2]; a[3] 0.0 -a[1]; -a[2] a[1] 0.0]

@testset "Rigid pylon (Bohnisch mount) model" begin
    base = support_config(:rigid_pylon)
    # Point masses on the shaft line (positions from the pivot, + downstream).
    e = -0.2
    masses,positions = [8.8,25.0],[-0.4,-0.3]
    rigid = (; base.rigid_pylon...,pivot_from_ea_m=e,hub_from_pivot_m=-0.4,
        mass_kg=sum(masses),first_moment_kgm=sum(masses .* positions),
        transverse_inertia_kgm2=sum(masses .* positions .^ 2))
    cp = create_NonlinearWingPropellerProblem(merge(base,(rigid_pylon=rigid,)))
    rotor = cp.rotors[1]
    # Kinetic energy of the points: v = v_A + ω_A x r_EA + θ e1 x r_P + ψ e3 x r_P (S axes).
    Mpoints = zeros(8,8)
    for (m,x) in zip(masses,positions)
        rP,rEA = [0.0,x,0.0],[0.0,x + e,0.0]
        J = hcat(Matrix{Float64}(I,3,3),-skew3(rEA),cross([1.0,0,0],rP),cross([0,0,1.0],rP))
        Mpoints .+= m .* (J' * J)
    end
    Q = zeros(8,8)
    Q[1:3,1:3] .= R_U_S
    Q[4:6,4:6] .= R_U_S
    Q[7:8,7:8] .= Matrix{Float64}(I,2,2)
    MS = Q' * rotor.M0 * Q
    # Point masses have no inertia about the shaft (S chord, index 5).
    keep = [1,2,3,4,6,7,8]
    @test MS[keep,keep] ≈ Mpoints[keep,keep] atol = 1e-12
    # Pitch-plane blocks as assembled in wing_propeller_aeroelastic/cases/bohnisch_case.jl.
    q = rigid_pylon_properties(cp.reference,merge(rigid,(transverse_inertia_kgm2=4.85,)))
    S = 8.8 * -0.4 + 25.0 * -0.3
    @test q.first_moment ≈ S
    @test q.cross_inertia ≈ 4.85 + e * S
    @test q.wing_first_moment ≈ S + e * 33.8
    @test q.wing_inertia ≈ 4.85 + e^2 * 33.8 + 2e * S
    # Rigid hub kinematics: fixed distance from the pivot, rotation about the pivot.
    poses = CA._aero_wing_poses(cp)
    for eta in ([0.0,0.0],[0.05,-0.03],[-0.08,0.06])
        g = CA.coupled_grids(cp.reference,poses,eta,0.0)[2]
        pivot = g.pivots[1] + [e,0.0,0.0]
        @test g.centers[1] ≈ pivot atol = 1e-12
        @test norm(g.hubs[1] - pivot) ≈ 0.4 rtol = 1e-12
    end
    # Default rigid pylon (pivot on the elastic axis, Chang masses): the wing
    # carrier block equals the reduced support's (the same rigid body), and the
    # springs keep Chang's uncoupled mount frequencies.
    cpDefault = create_NonlinearWingPropellerProblem(base)
    reduced = ReducedRotor(cpDefault.reference,1)
    @test cpDefault.rotors[1].M0[1:6,1:6] ≈ reduced.M0[1:6,1:6] rtol = 1e-12
    qd = rigid_pylon_properties(cpDefault.reference,base.rigid_pylon)
    @test sqrt(qd.pitch_stiffness / qd.inertia) / 2pi ≈ base.structural.pitch_frequency_hz
    @test norm(CA.coupled_grids(cpDefault.reference,poses,[0.1,0.0],0.0)[2].hubs[1] -
               poses.positions[:,cpDefault.rotors[1].attachment_node]) ≈ cpDefault.reference.parameters.L_pylon rtol = 1e-12
end

# Cache of the dry responses (reuseDryResponses at the top).
using Serialization
const DRY_CACHE = joinpath(@__DIR__,"..","output","dry_responses.jls")
responses = Dict{Tuple{Symbol,Float64},Any}()
models = Dict{Tuple{Symbol,Float64},Any}()
cached = reuseDryResponses && isfile(DRY_CACHE)
cached && (responses = deserialize(DRY_CACHE))
for support in (:reduced,:rigid_pylon,:beam_pylon),spin in SPIN_SCALES
    support == :rigid_pylon && spin < 0 && continue
    cp = create_NonlinearWingPropellerProblem(support_config(support; end_time_s=DRY_DURATION,time_step_s=DRY_DT))
    set_spin_scale!(cp,spin)
    support == :beam_pylon || (models[(support,spin)] = linear_support_model(cp))
    cached && continue
    seconds = @elapsed responses[(support,spin)] = dry_response!(cp)
    println("Dry response $support, spin x$spin: $(round(seconds; digits=1)) s")
    flush(stdout)
end
mkpath(dirname(DRY_CACHE))
serialize(DRY_CACHE,responses)

"""Linear Chang response to the same pitch pulse (pitch and yaw of rotor 1)."""
function linear_pulse_response(model,time; pulse_nm=20.0,pulse_start_s=0.005,pulse_duration_s=0.02)
    n = size(model.M,1)
    load(t) = begin
        f = zeros(n)
        phase = (t - pulse_start_s) / pulse_duration_s
        0 < phase < 1 && (f[n-1] = pulse_nm * sinpi(phase)^2)
        f
    end
    q = linear_response(model,time,load)
    return (; pitch=q[n-1,:],yaw=q[n,:])
end

relative_difference(a,b) = maximum(abs,a .- b) / maximum(abs,b)
couplingRows = Any[]

# One outer testset so a failure in one group still runs and prints the others.
@testset "Dry whirl verification" begin
@testset "Gyroscopic pitch-yaw coupling (dry)" begin
    for support in (:reduced,:rigid_pylon,:beam_pylon)
        on,off = responses[(support,1.0)],responses[(support,0.0)]
        yawOn = maximum(abs,on.yaw)
        # Most of the yaw comes from the spin; the rest is the wing's bending
        # coupling (EIzy), which also exists in the linear model.
        @test yawOn > 0.1maximum(abs,on.pitch)
        @test maximum(abs,off.yaw) < 0.1yawOn
        for spin in SPIN_SCALES
            haskey(responses,(support,spin)) || continue
            r = responses[(support,spin)]
            row = (; support,spin,pitch_max=maximum(abs,r.pitch),yaw_max=maximum(abs,r.yaw),
                pitch_error=NaN,yaw_error=NaN)
            if support != :beam_pylon
                # Nonlinear dry march against the linear Chang model over 0.25 s
                # (about two whirl periods, before wing-model phase drift).
                l = linear_pulse_response(models[(support,spin)],r.time)
                k = findall(<=(0.25),r.time)
                row = merge(row,(; pitch_error=relative_difference(r.pitch[k],l.pitch[k]),
                    yaw_error=relative_difference(r.yaw[k],l.yaw[k])))
                @test row.pitch_error < 0.05
                @test row.yaw_error < (spin == 0 ? 0.15 : 0.05)
            end
            push!(couplingRows,row)
        end
    end
end

println("\nDry pitch-pulse response (20 N m): maxima and difference to the linear model, t <= 0.25 s")
println(rpad("support",13),lpad("spin",6),lpad("max pitch",12),lpad("max yaw",12),
    lpad("pitch err %",13),lpad("yaw err %",11))
for r in couplingRows
    println(rpad(String(r.support),13),lpad(r.spin,6),lpad(round(r.pitch_max; sigdigits=4),12),
        lpad(round(r.yaw_max; sigdigits=4),12),lpad(round(100r.pitch_error; digits=2),13),
        lpad(round(100r.yaw_error; digits=2),11))
end

function identify(r)
    k = findall(>=(FIT_START),r.time)
    channels = [r.pitch[k],r.yaw[k],r.heave[k],r.twist[k]]
    channels = [c ./ max(maximum(abs,c),eps()) for c in channels]
    return matrix_pencil(channels,DRY_DT)
end

rows = Any[]
@testset "Whirl frequencies against the linear model (dry)" begin
    for support in (:reduced,:rigid_pylon,:beam_pylon),spin in (1.0,0.0)
        id = identify(responses[(support,spin)])
        reference = support == :beam_pylon ? models[(:reduced,spin)] : models[(support,spin)]
        linear = trapezoidal_frequency.(linear_frequencies(reference),DRY_DT)
        # Modes visible in pitch or yaw.
        pylon = findall(i -> max(id.amplitudes[1][i],id.amplitudes[2][i]) > 0.05,
            eachindex(id.frequencies))
        for i in pylon
            f = id.frequencies[i]
            j = argmin(abs.(linear .- f))
            difference = 100 * (f / linear[j] - 1)
            push!(rows,(; support,spin,identified=f,linear=linear[j],difference,
                pitch=id.amplitudes[1][i],yaw=id.amplitudes[2][i],damping=id.damping[i]))
            support == :beam_pylon || @test abs(difference) < 1.5
        end
    end
end

println("\nDry pitch/yaw modes (Hz; linear = Chang wing + support blocks, mapped to the")
println("trapezoidal rule at dt=$DRY_DT s; beam pylon compared with the reduced support)")
println(rpad("support",13),lpad("spin",6),lpad("identified",12),lpad("linear",10),lpad("diff %",9),
    lpad("pitch amp",11),lpad("yaw amp",10),lpad("damping",10))
for r in rows
    println(rpad(String(r.support),13),lpad(r.spin,6),lpad(round(r.identified; digits=3),12),
        lpad(round(r.linear; digits=3),10),lpad(round(r.difference; digits=2),9),
        lpad(round(r.pitch; digits=3),11),lpad(round(r.yaw; digits=3),10),
        lpad(round(r.damping; sigdigits=2),10))
end
end
