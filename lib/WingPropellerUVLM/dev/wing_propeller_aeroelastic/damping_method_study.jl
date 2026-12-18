# Damping identification against exact eigenvalues: a twin-pylon whirl model.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/damping_method_study.jl
#
# Two pylons (pitch θ, yaw ψ; complex coordinate z = θ + iψ) with gyroscopic
# coupling, aerodynamic damping and aerodynamic cross-stiffness (quasi-steady
# whirl form) are joined by a coupling stiffness that stands for the wing:
#   I z̈ᵢ + (cᵢ + cₐV − iIₓΩ) żᵢ + (Kᵢ + i k꜀V²) zᵢ − κ z_j = Mᵢ(t)
# Each pylon alone is calibrated to a backward-whirl frequency and flutter speed.
# The coupled eigenvalues give the reference flutter point of each backward-whirl
# mode. Impulse responses of the same model are then analysed as the run_case
# histories are: moving block on each propeller's pitch, and ERA of all pylon
# channels.

using LinearAlgebra,Statistics,Printf,Plots
include(joinpath(@__DIR__,"WhirlIdentification.jl"))
using .WhirlIdentification

# Pylon and rotor (Chang pylon inertia and rotor inertia; windmilling RPM ∝ V)
pylonInertia = 20.8          # kg m², pitch and yaw about the pivot
spinInertia = 2.63           # kg m²
rpmAt65 = 1232.63301527      # constant advance ratio: Ω = Ω₆₅ V/65
isolatedFlutterSpeed = (81.92,84.06)  # inboard, outboard (Chang's values, as calibration targets)
growthSlope = 0.30           # dσ/dV of an isolated pylon at its flutter speed, 1/s per m/s
                             # (run_case: about 0.45; this quasi-steady form peaks near 0.33)
structuralShare = 0.9        # structural part of the total pylon damping at flutter

# Regimes: backward-whirl frequency of each pylon at its flutter speed, and the
# coupling stiffness κ (N m/rad). κ is set from a target participation of the
# other propeller in the inboard-dominated mode at 83 m/s (as identified in run_case).
regimes = [
    (name="localized: 0.5 Hz apart, weak coupling",frequency=(4.0,3.5),participation=0.10),
    (name="as identified in run_case: 0.1 Hz apart, strong mixing",frequency=(4.0,3.9),participation=0.45),
    (name="0.1 Hz apart, weak coupling",frequency=(4.0,3.9),participation=0.10)]

# Excitation and records (as run_case: sin² pitch-moment pulse)
impulseMagnitude = 1000.0    # N m
impulseStart = 0.1
impulseDuration = 0.2
timeStep = 5.17e-4           # s (5° azimuth at 85 m/s)
speeds = 77.0:0.5:89.0
records = [(label="impulse P2, 5 s",impulse=2,endTime=5.0),
    (label="impulse P1, 5 s",impulse=1,endTime=5.0),
    (label="impulse P2, 15 s",impulse=2,endTime=15.0),
    (label="impulse P1, 15 s",impulse=1,endTime=15.0),
    (label="impulse P2, 30 s",impulse=2,endTime=30.0)]
outputDirectory = joinpath(@__DIR__,"output","damping_method_study")

# ---------------------------------------------------------------- model
Ω(V) = rpmAt65*2π/60*V/65
G(V) = spinInertia*Ω(V)

"""Isolated pylon: stiffness and structural damping giving σ = 0 at (f, V_f)."""
function calibrate_pylon(f,Vf,kc,ca)
    ω = 2π*f                      # backward whirl: s = -iω
    K = pylonInertia*ω^2 + G(Vf)*ω
    cs = kc*Vf^2/ω - ca*Vf
    return (K=K,cs=cs)
end

function system_matrices(V,pylons,κ,kc,ca)
    n = length(pylons)
    M = pylonInertia*Matrix{ComplexF64}(I,n,n)
    D = Diagonal([p.cs + ca*V - im*G(V) for p in pylons]) |> Matrix{ComplexF64}
    K = Diagonal([p.K + im*kc*V^2 for p in pylons]) |> Matrix{ComplexF64}
    n == 2 && (K[1,2] = K[2,1] = -κ)
    A = [zeros(n,n) I; -(M\K) -(M\D)]
    return A,M
end

"""Backward-whirl eigenvalues (σ, f) labelled by the dominant pylon."""
function backward_modes(V,pylons,κ,kc,ca)
    A,_ = system_matrices(V,pylons,κ,kc,ca)
    E = eigen(A)
    n = length(pylons)
    bw = [k for k in eachindex(E.values) if imag(E.values[k]) < 0]  # backward: s = σ - iω
    out = Dict{Int,Any}()
    for k in bw
        φ = E.vectors[1:n,k]
        i = argmax(abs.(φ))
        out[i] = (σ=real(E.values[k]),f=-imag(E.values[k])/2π,
            ratio=n == 2 ? abs(φ[3-i])/abs(φ[i]) : 0.0)
    end
    return out
end

"""Find kc (and ca) giving the target slope of an isolated pylon."""
function calibrate_aero(f,Vf)
    function slope(kc)
        ca = (1-structuralShare)*kc*Vf/(2π*f)
        p = calibrate_pylon(f,Vf,kc,ca)
        h = 0.01
        s(V) = backward_modes(V,[p],0.0,kc,ca)[1].σ
        return (s(Vf+h)-s(Vf-h))/(2h)
    end
    lo,hi = 1e-3,6.0            # slope rises with kc up to about kc = 7
    for _ in 1:80
        mid = sqrt(lo*hi)
        slope(mid) < growthSlope ? (lo = mid) : (hi = mid)
    end
    kc = sqrt(lo*hi)
    return kc,(1-structuralShare)*kc*Vf/(2π*f)
end

function simulate(V,pylons,κ,kc,ca,impulse,endTime)
    A,M = system_matrices(V,pylons,κ,kc,ca)
    n = length(pylons)
    B = zeros(ComplexF64,2n); B[n+impulse] = 1/pylonInertia
    u(t) = impulseStart <= t <= impulseStart+impulseDuration ?
        impulseMagnitude*sin(π*(t-impulseStart)/impulseDuration)^2 : 0.0
    steps = round(Int,endTime/timeStep)
    x = zeros(ComplexF64,2n)
    history = zeros(steps+1,2n)
    f(t,x) = A*x + B*u(t)
    for k in 1:steps
        t = (k-1)*timeStep; h = timeStep
        k1 = f(t,x); k2 = f(t+h/2,x+h/2*k1); k3 = f(t+h/2,x+h/2*k2); k4 = f(t+h,x+h*k3)
        x += h/6*(k1+2k2+2k3+k4)
        history[k+1,:] .= rad2deg.(vcat([[real(x[i]),imag(x[i])] for i in 1:n]...))
    end
    return collect(0:steps) .* timeStep,history   # columns: θ1 ψ1 θ2 ψ2 (deg)
end

"""First speed where σ(V) changes from ≤ 0 to > 0, linearly interpolated."""
function crossing(V,σ)
    for k in 1:length(V)-1
        if isfinite(σ[k]) && isfinite(σ[k+1]) && σ[k] <= 0 < σ[k+1]
            return V[k] - σ[k]*(V[k+1]-V[k])/(σ[k+1]-σ[k])
        end
    end
    return NaN
end

# ---------------------------------------------------------------- study
mkpath(outputDirectory)
default(fontfamily="sans-serif",titlefontsize=9,guidefontsize=8,tickfontsize=7,legendfontsize=7,
    framestyle=:box,grid=true,gridalpha=0.15)
BLUE,ORANGE = colorant"#257de0",colorant"#f47230"
summary = open(joinpath(outputDirectory,"flutter_speeds.csv"),"w")
println(summary,"regime,method,inboard_flutter_mps,outboard_flutter_mps")
kc,ca = calibrate_aero(regimes[1].frequency[1],isolatedFlutterSpeed[1])
@printf("aerodynamic terms: kc = %.3f N m/rad/(m/s)^2, ca = %.3f N m s/rad/(m/s)\n",kc,ca)

for (r,regime) in enumerate(regimes)
    pylons = [calibrate_pylon(regime.frequency[i],isolatedFlutterSpeed[i],kc,ca) for i in 1:2]
    # κ from the target participation at 83 m/s
    lo,hi = 0.0,0.5*pylons[1].K
    for _ in 1:60
        mid = (lo+hi)/2
        backward_modes(83.0,pylons,mid,kc,ca)[1].ratio < regime.participation ? (lo = mid) : (hi = mid)
    end
    κ = (lo+hi)/2
    exact = [backward_modes(V,pylons,κ,kc,ca) for V in speeds]
    σexact = [[e[i].σ for e in exact] for i in 1:2]
    println("\n=== Regime $r: $(regime.name)")
    at83 = backward_modes(83.0,pylons,κ,kc,ca)
    @printf("  κ = %.1f N m/rad; at 83 m/s: BW1 %.3f Hz (other pylon %.2f), BW2 %.3f Hz (other pylon %.2f)\n",κ,
        at83[1].f,at83[1].ratio,at83[2].f,at83[2].ratio)
    Vex = (crossing(speeds,σexact[1]),crossing(speeds,σexact[2]))
    @printf("  eigenvalues (reference): inboard BW1 %.2f m/s, outboard BW2 %.2f m/s\n",Vex...)
    println(summary,join(("\"$(regime.name)\"","eigenvalues",Vex...),","))

    plt = plot(speeds,σexact[1];color=BLUE,lw=2,label="eigenvalue BW1 (inboard-dominated)",
        title="Regime $r: $(regime.name)",xlabel="V (m/s)",ylabel="growth rate σ or λ (1/s)",legend=:topleft,
        size=(950,560))
    plot!(plt,speeds,σexact[2];color=ORANGE,lw=2,label="eigenvalue BW2 (outboard-dominated)")
    hline!(plt,[0.0];color=:gray,lw=0.8,label=false)
    for (k,record) in enumerate(records)
        λ = zeros(length(speeds),2); λera = fill(NaN,length(speeds),2); r2 = zeros(length(speeds),2)
        spread = zeros(length(speeds),2)
        for (j,V) in enumerate(speeds)
            t,y = simulate(V,pylons,κ,kc,ca,record.impulse,record.endTime)
            window = (impulseStart,record.endTime-0.1)
            for i in 1:2
                v = moving_block_validity(t,y[:,2i-1],window;shifts=(0.0,0.5),
                    block_overlap=record.endTime > 5 ? 0.98 : nothing)
                λ[j,i] = v.λ; r2[j,i] = v.r2; spread[j,i] = v.spread
            end
            if k == 1
                m = whirl_modes(t,y,(1.0,record.endTime))
                λera[j,:] .= (m.inboard.σ,m.outboard.σ)
            end
        end
        Vmb = (crossing(speeds,λ[:,1]),crossing(speeds,λ[:,2]))
        @printf("  moving block, %-17s: P1 pitch %.2f m/s, P2 pitch %.2f m/s   (min R² %.2f / %.2f; max λ change with window start %.2f / %.2f 1/s)\n",
            record.label,Vmb...,minimum(r2[:,1]),minimum(r2[:,2]),maximum(spread[:,1]),maximum(spread[:,2]))
        println(summary,join(("\"$(regime.name)\"","\"moving block, $(record.label)\"",Vmb...),","))
        marker = (:circle,:utriangle,:diamond,:dtriangle,:star5)[k]
        scatter!(plt,speeds,λ[:,1];color=BLUE,marker,ms=3,msw=0,label="moving block P1 pitch, $(record.label)")
        scatter!(plt,speeds,λ[:,2];color=ORANGE,marker,ms=3,msw=0,label="moving block P2 pitch, $(record.label)")
        if k == 1
            Vera = (crossing(speeds,λera[:,1]),crossing(speeds,λera[:,2]))
            @printf("  ERA, impulse P2, 5 s          : BW1 %.2f m/s, BW2 %.2f m/s   (max |σ_ERA − σ_exact| %.3f 1/s)\n",Vera...,
                maximum(abs.(filter(isfinite,vcat(λera[:,1] .- σexact[1],λera[:,2] .- σexact[2])))))
            println(summary,join(("\"$(regime.name)\"","\"ERA, $(record.label)\"",Vera...),","))
            plot!(plt,speeds,λera[:,1];color=BLUE,ls=:dash,lw=1,label="ERA BW1, $(record.label)")
            plot!(plt,speeds,λera[:,2];color=ORANGE,ls=:dash,lw=1,label="ERA BW2, $(record.label)")
        end
        flush(stdout)
    end
    ylims!(plt,(-1.5,1.5))
    savefig(plt,joinpath(outputDirectory,"regime_$(r).png"))
end
close(summary)
println("\nresults in ",outputDirectory)
