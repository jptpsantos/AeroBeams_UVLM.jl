# Isolated whirl flutter of the Pazy nacelle: the screening that selects the mount
# frequency before the coupled nonlinear runs (run_mount_sweep.jl, README.md
# "Mount frequency").
#
# Rigid wing; the nacelle is the rigid body of config.nacelle on pitch and yaw springs
# at the pivot; the rotor turns at the speed of config.propeller.operation at each
# airspeed (constant rpm, or rpm proportional to the airspeed). The propeller loads
# are the quasi-steady Houbolt–Reed derivatives with Rodden's corrections (local
# resultant Mach number, Theodorsen lag at k = c/(2R√(0.75²+μ²))), the formulas of
# dev/chang_eigenvalue/ChangEigenvalueModel.jl and dev/pazy_propeller/PazyPropellerDesign.jl.
# They assume a windmilling rotor (no mean blade load) and a lift slope of 2π, and
# they leave out the wing modes, the wing–rotor aerodynamic interference and every
# nonlinearity: they place the mount, and the coupled model then checks it.

using QuadGK: quadgk
using SpecialFunctions: hankelh2

const SOUND_SPEED_MPS = 340.3

"""
    houbolt_reed_derivatives(propeller, speed, Ω)

Houbolt–Reed blade integrals and Rodden derivatives of the rotor (`radius_m`,
`root_radius_m`, `chord_m`, `blades`) at airspeed `speed` and rotor speed `Ω`,
advance ratio μ = V/(ΩR). Returns the pitch (θ, q) and yaw (ψ, r) derivatives of the
normal force (z, y) and moment (m, n) coefficients.
"""
function houbolt_reed_derivatives(propeller,speed,Ω)
    R,c,Nb = propeller.radius_m,propeller.chord_m,propeller.blades
    η0 = propeller.root_radius_m / R
    μ = speed / (Ω * R)
    mach = speed / SOUND_SPEED_MPS
    k = c / (2R * sqrt(0.75^2 + μ^2))
    C = hankelh2(1,k) / (hankelh2(1,k) + im * hankelh2(0,k))
    F,G = real(C),imag(C)
    A = R * (1 - η0^2) / (c * (1 - η0))
    factor(x) = 2 + A * sqrt(1 - min(mach^2 * (1 + x^2 / μ^2),0.75))
    i1, = quadgk(x -> μ^2 / (sqrt(μ^2 + x^2) * factor(x)),η0,1.0)
    i2, = quadgk(x -> μ * x^2 / (sqrt(μ^2 + x^2) * factor(x)),η0,1.0)
    i3, = quadgk(x -> x^4 / (sqrt(μ^2 + x^2) * factor(x)),η0,1.0)
    I1,I2,I3 = (Nb / 4 * F * A) .* (i1,i2,i3)
    J1,J2,J3 = (Nb / 4 * G * A) .* (i1,i2,i3)
    s = Ω * c / speed
    Czθ,Cmθ,Cyθ,Cnθ = -4s * I1,-2s * J2,-4s * J1,-2s * I2
    Czq,Cmq,Cyq,Cnq = 4s * J2,-2s * I3,-4s * I2,2s * J3
    return (; Czθ,Cmθ,Cyθ,Cnθ,Czq,Cmq,Cyq,Cnq,
        Czψ=Cyθ,Cmψ=-Cnθ,Cyψ=-Czθ,Cnψ=Cmθ,Czr=Cyq,Cmr=-Cnq,Cyr=-Czq,Cnr=Cmq)
end

"""
    isolated_whirl_matrix(config, mountFrequency, speed; aerodynamics=true)

State matrix of the rigid nacelle of the resolved Pazy configuration
(`resolve_pazy_config`) on pitch/yaw springs of frequency `mountFrequency` (Hz) on the
rigid wing, at airspeed `speed`, state [θ, ψ, θ̇, ψ̇]: M = I_P,
C = 2ζ√(I_P K) + gyroscopic − C_a, K = K − K_a, with the hub `hub_from_pivot_m`
ahead of the pivot. `aerodynamics=false` drops C_a and K_a (spinning rotor in vacuo).

The gyroscopic block is [0 −h; h 0] with the signed spin momentum h = −I_x Ω, the
convention of the Houbolt–Reed derivatives as used in the Chang V-g-f model
(`dev/chang_eigenvalue`: `Ix = -p.Ix_prop`). With it the unstable mode is a backward
whirl, as in classical propeller whirl flutter (`isolated_whirl_mode`).
"""
function isolated_whirl_matrix(config,mountFrequency,speed; aerodynamics::Bool=true)
    return _whirl_state_matrix(_whirl_terms(config,speed; aerodynamics),mountFrequency)
end

# The mount-independent terms of isolated_whirl_matrix at one airspeed: the propeller
# derivatives (quadrature) are computed once for every mount frequency.
function _whirl_terms(config,speed; aerodynamics::Bool=true)
    pr,n = config.propeller,config.nacelle
    ρ = config.simulation.air_density_kgpm3
    Ω = pazy_operating_point(pr,pazy_rotor_numerics(config),speed).Ω
    d = houbolt_reed_derivatives(pr,speed,Ω)
    R,e,V = pr.radius_m,n.hub_from_pivot_m,speed
    k1,k2 = 0.5ρ * V^2 * pi * R^2,ρ * V^2 * pi * R^3
    Ka = [k2*d.Cmθ+e*k1*d.Czθ k2*d.Cmψ+e*k1*d.Czψ;
        k2*d.Cnθ-e*k1*d.Cyθ k2*d.Cnψ-e*k1*d.Cyψ]
    Ca = [k2*d.Cmθ*e/V+k2*d.Cmq*R/V+e*k1*d.Czθ*e/V+e*k1*d.Czq*R/V k2*d.Cmψ*e/V+k2*d.Cmr*R/V+e*k1*d.Czψ*e/V+e*k1*d.Czr*R/V;
        k2*d.Cnθ*e/V+k2*d.Cnq*R/V-e*k1*d.Cyθ*e/V-e*k1*d.Cyq*R/V k2*d.Cnψ*e/V+k2*d.Cnr*R/V-e*k1*d.Cyψ*e/V-e*k1*d.Cyr*R/V]
    aerodynamics || (Ka = zero(Ka); Ca = zero(Ca))
    return (; Ka,Ca,I_P=n.pitch_yaw_inertia_kgm2,h=-n.spin_inertia_kgm2 * Ω,ζ=n.damping_ratio)
end

function _whirl_state_matrix(t,mountFrequency)
    K = t.I_P * (2pi * mountFrequency)^2
    E = Matrix(1.0I,2,2)
    C = 2t.ζ * sqrt(t.I_P * K) * E + [0.0 -t.h; t.h 0.0] - t.Ca
    return [zeros(2,2) E; -(K * E - t.Ka) / t.I_P -C / t.I_P]
end

"""
    isolated_whirl_eigenvalues(config, mountFrequency, speed)

Eigenvalues (1/s) of `isolated_whirl_matrix`.
"""
isolated_whirl_eigenvalues(config,mountFrequency,speed) =
    eigvals(isolated_whirl_matrix(config,mountFrequency,speed))

"""
    isolated_whirl_mode(config, mountFrequency, speed)

Least stable mode of the isolated nacelle: its eigenvalue (positive frequency) and its
whirl direction, `:backward` or `:forward`. The direction compares the sense of
rotation of the nacelle axis, sign Im(θ̄ ψ), with that of the forward mode of the
spinning rotor in vacuo (the higher-frequency gyroscopic mode).
"""
function isolated_whirl_mode(config,mountFrequency,speed)
    F = eigen(isolated_whirl_matrix(config,mountFrequency,speed))
    i = argmax(real.(F.values))
    λ,v = F.values[i],F.vectors[1:2,i]
    if imag(λ) < 0
        λ,v = conj(λ),conj(v)
    end
    D = eigen(isolated_whirl_matrix(config,mountFrequency,speed; aerodynamics=false))
    j = argmax(imag.(D.values))
    sense(u) = sign(imag(conj(u[1]) * u[2]))
    direction = sense(v) == sense(D.vectors[1:2,j]) ? :forward : :backward
    return (; eigenvalue=λ,direction)
end

"""
    pazy_speed_range(config)

Airspeeds (m/s) at which the rotor of the resolved configuration has an operating
point: the advance ratios of the trim table at constant rpm; any airspeed at
constant pitch or for the :xu_scaled rotor.
"""
function pazy_speed_range(config)
    pr = config.propeller
    (pr.operation == :constant_pitch || pr.design == :xu_scaled || !isnothing(pr.beta75_deg)) && return (0.0,Inf)
    rows = pazy_windmilling_table(pazy_trim_key(pr,pazy_rotor_numerics(config)))
    nD = pr.rpm / 60 * 2pr.radius_m
    return (first(rows).advance_ratio * nD,last(rows).advance_ratio * nD)
end

"""
    isolated_whirl_speed(config, mountFrequency; speeds)

Lowest airspeed of the grid `speeds` (refined by bisection) at which a mode of the
isolated nacelle becomes unstable, the frequency (Hz) of that mode and its whirl
direction (`isolated_whirl_mode`). Returns `speed = Inf` if no grid speed is unstable. Grid speeds outside `pazy_speed_range`
are skipped.
"""
function isolated_whirl_speed(config,mountFrequency; speeds=10.0:0.5:120.0)
    lower,upper = pazy_speed_range(config)
    grid = [V for V in speeds if lower <= V <= upper]
    unstable(V) = maximum(real,isolated_whirl_eigenvalues(config,mountFrequency,V)) > 0
    isempty(grid) && return (; speed=Inf,frequency_hz=NaN,direction=:none)
    unstable(first(grid)) && return (; speed=first(grid),frequency_hz=NaN,direction=:none)
    previous = first(grid)
    for V in grid
        if unstable(V)
            a,b = previous,V
            for _ = 1:30
                m = (a + b) / 2
                unstable(m) ? (b = m) : (a = m)
            end
            mode = isolated_whirl_mode(config,mountFrequency,b)
            return (; speed=b,frequency_hz=imag(mode.eigenvalue) / 2pi,mode.direction)
        end
        previous = V
    end
    return (; speed=Inf,frequency_hz=NaN,direction=:none)
end

"""
    mount_frequency_for_whirl_speed(config, targetSpeed; bounds=(0.5,500.0))

Mount frequency (Hz) that puts the isolated whirl speed at `targetSpeed`: the mount
of neutral stability at that airspeed, by bisection in log f (50 steps; a softer
mount is unstable there, a stiffer one stable). It is the whirl speed of
`isolated_whirl_speed` when the whirl speed grows with the mount frequency, as it
does for the Pazy rotors (validation/test_pazy_propeller.jl checks the two against
each other). NaN if the bounds do not bracket it. At constant rpm `targetSpeed` must
lie in `pazy_speed_range`.
"""
function mount_frequency_for_whirl_speed(config,targetSpeed; bounds=(0.5,500.0))
    a,b = bounds
    terms = _whirl_terms(config,targetSpeed)
    unstable(f) = maximum(real,eigvals(_whirl_state_matrix(terms,f))) > 0
    unstable(a) && !unstable(b) || return NaN
    for _ = 1:50
        m = sqrt(a * b)
        unstable(m) ? (a = m) : (b = m)
    end
    return sqrt(a * b)
end

"""
    gyroscopic_whirl_frequencies(config, mountFrequency, speed)

Undamped backward and forward whirl frequencies (Hz) of the nacelle without
aerodynamic loads at the rotor speed of `speed`: I_P ω² ∓ H ω − K = 0, H = I_x Ω.
"""
function gyroscopic_whirl_frequencies(config,mountFrequency,speed)
    n = config.nacelle
    Ω = pazy_operating_point(config.propeller,pazy_rotor_numerics(config),speed).Ω
    I_P,H = n.pitch_yaw_inertia_kgm2,n.spin_inertia_kgm2 * Ω
    ωm,a = 2pi * mountFrequency,H / (2I_P)
    root = sqrt(a^2 + ωm^2)
    return (; backward_hz=(root - a) / 2pi,forward_hz=(root + a) / 2pi,
        gyroscopic_ratio=H / (I_P * ωm))
end
