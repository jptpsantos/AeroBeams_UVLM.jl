# Design study of a realistic propeller and nacelle for the Pazy wing.
#
# Not a similarity scaling: the rotor, motor and nacelle are built from real
# small-UAV components, and the mount stiffness is chosen so that propeller whirl
# falls inside the Pazy tunnel range. Three screening tools:
#   1. component build-up of the nacelle rigid body about the pivot (mass, first
#      moment, pitch/yaw inertia, spin inertia) and the operating point of a
#      windmilling rotor (rpm, rpm limit, tip Mach, Reynolds number);
#   2. the Pazy wing (create_Pazy, tip rod) with the non-rotating nacelle as a
#      point inertia: in-vacuo modes and the native strip-theory flutter speed;
#   3. isolated whirl flutter of the rigid nacelle on pitch/yaw springs, rigid wing,
#      with the Houbolt–Reed quasi-steady propeller derivatives of
#      dev/chang_eigenvalue/ChangEigenvalueModel.jl (same formulas).
# The selected configuration is then run in the coupled UVLM model
# (examples/nonlinear_wing_propeller, model = :pazy).

using LinearAlgebra, QuadGK, SpecialFunctions, Printf
import AeroBeams as AB

const AIR_DENSITY = 1.225       # kg/m^3, tunnel
const SOUND_SPEED = 340.3       # m/s
const KINEMATIC_VISCOSITY = 1.46e-5 # m^2/s, 15 °C

"""Pazy wing data used by the study (nominal mesh, straight wing)."""
function pazy_geometry()
    nElements,span,chord,referenceAxis,normalizedNodes = AB.geometrical_properties_Pazy(; mesh=:nominal,Λ=0.0,
        useAePW3Matrices=false)
    # Distance of the beam reference axis (elastic axis) aft of the leading edge.
    return (; nElements,span,chord,referenceAxis,eaFromLE=referenceAxis * chord,
        stations=span .* normalizedNodes)
end

"""
    rotor(; name, diameter_m, blades, chord_over_radius, pitch_over_diameter, mass_kg,
          spin_inertia_kgm2, root_fraction=0.15, max_rpm=150000/(diameter in inches))

A constant-pitch rotor. `chord_over_radius` is the chord at 0.75R, used as the
constant UVLM chord. Windmilling (zero load in the inviscid model) at advance
ratio J = P/D, i.e. beta75 = atan(J/(0.75π)).
"""
function rotor(; name,diameter_m,blades,chord_over_radius,pitch_over_diameter,mass_kg,
    spin_inertia_kgm2,root_fraction=0.15,max_rpm=150000 / (diameter_m / 0.0254))
    R = diameter_m / 2
    J = pitch_over_diameter
    return (; name,diameter_m,R,blades,chord_m=chord_over_radius * R,root_radius_m=root_fraction * R,
        advance_ratio=J,beta75_deg=atand(J / (0.75pi)),mass_kg,spin_inertia_kgm2,max_rpm,
        solidity=blades * chord_over_radius / pi)
end

"""Operating point of a windmilling rotor at airspeed V: rpm, tip Mach, Re at 0.75R."""
function operating_point(r,V)
    Ω = pi * V / (r.advance_ratio * r.R)
    W75 = hypot(V,0.75Ω * r.R)
    return (; V,Ω,rpm=Ω * 30 / pi,rpm_margin=r.max_rpm / (Ω * 30 / pi),
        tip_mach=hypot(V,Ω * r.R) / SOUND_SPEED,reynolds75=W75 * r.chord_m / KINEMATIC_VISCOSITY)
end

"""
    nacelle(components; pivot_x=0.0)

Rigid nacelle from point components `(name, mass, x, transverse_inertia,
spin_inertia)`, with x along the flow (+ downstream) from the elastic axis and
the inertias about each component's own centre of mass. Returns the mass, first
moment S, pitch/yaw inertia I_P about the pivot, spin inertia and centre of mass.
"""
function nacelle(components; pivot_x=0.0)
    m = sum(c.mass for c in components)
    S = sum(c.mass * (c.x - pivot_x) for c in components)
    I_P = sum(c.transverse_inertia + c.mass * (c.x - pivot_x)^2 for c in components)
    Ix = sum(c.spin_inertia for c in components)
    xCg = pivot_x + S / m
    I_cm = I_P - S^2 / m
    I_cm >= Ix / 2 || @warn "Nacelle transverse inertia about the centre of mass is below Ix/2"
    return (; mass_kg=m,first_moment_kgm=S,pitch_yaw_inertia_kgm2=I_P,spin_inertia_kgm2=Ix,
        centre_of_mass_x=xCg,centre_inertia_kgm2=I_cm,pivot_x,components)
end

"""Spin inertia of a blade set ≈ 0.21 m R² (70 % of the mass in tapered blades, k ≈ 0.55R)."""
blade_set_spin_inertia(m,R) = 0.21m * R^2

"""Point component of a nacelle: mass, x from the elastic axis (+ downstream), own inertias."""
component(name,mass,x; transverse=0.0,spin=0.0) = (; name,mass,x,transverse_inertia=transverse,spin_inertia=spin)

"""
Powered nacelle of rotor `r` with the hub at `xHub` on a wing whose leading edge is
`eaFromLE` ahead of the elastic axis: rotor, 2204-class motor, motor mount, fairing
and the moving half of the pivot flexure.
"""
function powered_nacelle(r,xHub,eaFromLE; motorMass=0.023,bellSpin=1.0e-6)
    nacelle([component("rotor",r.mass_kg,xHub; transverse=r.spin_inertia_kgm2 / 2,spin=r.spin_inertia_kgm2),
        component("motor (2204 class)",motorMass,xHub + 0.014; transverse=1.5e-6,spin=bellSpin),
        component("motor mount",0.003,xHub + 0.025),
        component("fairing",0.006,(xHub + 0.03 - eaFromLE) / 2; transverse=0.006 * 0.06^2 / 12),
        component("pivot flexure, moving part",0.004,-0.02)])
end

"""Unpowered nacelle: rotor on a bearing hub and shaft, fairing and flexure."""
function windmilling_nacelle(r,xHub,eaFromLE)
    nacelle([component("rotor",r.mass_kg,xHub; transverse=r.spin_inertia_kgm2 / 2,spin=r.spin_inertia_kgm2),
        component("bearing hub and shaft",0.008,xHub + 0.008; transverse=2e-7,spin=1e-7),
        component("fairing",0.004,(xHub + 0.015 - eaFromLE) / 2; transverse=0.004 * 0.06^2 / 12),
        component("pivot flexure, moving part",0.004,-0.02)])
end

"""The current Pazy case: Xu's nacelle scaled (examples/nonlinear_wing_propeller, cases/pazy_case.jl)."""
const XU_SCALED_NACELLE = (; mass_kg=0.0491474,first_moment_kgm=-4.343057e-3,pitch_yaw_inertia_kgm2=3.920345e-4,
    spin_inertia_kgm2=1.649451e-5,centre_of_mass_x=-4.343057e-3 / 0.0491474,
    centre_inertia_kgm2=3.920345e-4 - 4.343057e-3^2 / 0.0491474,pivot_x=0.0,components=())

"""Pazy with the non-rotating nacelle (point inertia) at structural station `node` (≥ 2)."""
function pazy_with_nacelle(n,node; aeroSolver=AB.QuasiSteady(),kwargs...)
    if isnothing(n)
        model, = AB.create_Pazy(; aeroSolver,withWingtipRod=true,gravityVector=zeros(3),kwargs...)
        return model
    end
    nElements,span,_,_ = AB.geometrical_properties_Pazy(; mesh=:nominal)
    _,yRef,_ = AB.reference_axis_Pazy(0.0; mesh=:nominal)
    element = node - 1
    # create_Pazy tip-mass frame (as the Pazy test scripts): x chord aft, y span, z up,
    # position from the spar tip; spin axis along x.
    J = Matrix(Diagonal([n.spin_inertia_kgm2,n.centre_inertia_kgm2,n.centre_inertia_kgm2]))
    model, = AB.create_Pazy(; aeroSolver,withWingtipRod=true,gravityVector=zeros(3),
        tipMasses=[n.mass_kg],ηtipMasses=[[n.centre_of_mass_x,yRef[node]-span,0.0]],
        tipMassesInertias=[J],tipMassesElementIDs=[element],kwargs...)
    return model
end

"""Lowest in-vacuo frequencies (Hz) of the Pazy wing with the nacelle at `node`."""
function pazy_frequencies(n,node; count=6)
    problem = AB.create_EigenProblem(model=pazy_with_nacelle(n,node),eigenmethod=:krylovkit,nev=60)
    AB.solve!(problem)
    return sort([imag(λ) / 2pi for λ in problem.eigensolution.λ if imag(λ) > 0])[1:count]
end

"""
    pazy_flutter_onset(n, node; pitch_deg=3, speeds)

First airspeed with a positive damping of an oscillatory mode (1–60 Hz), native
AeroBeams strip theory (Indicial) with the nacelle as a point inertia. Neither
the nacelle nor the rotor carries aerodynamic load here.
"""
function pazy_flutter_onset(n,node; pitch_deg=3.0,speeds=vcat(1e-2,2.0:2.0:90.0))
    solutions = AB.EigenSolution[]
    x0 = zeros(0)
    for U in speeds
        # Gravity off in both branches (the tunnel wing is vertical: gravity along the span).
        model = pazy_with_nacelle(n,node; aeroSolver=AB.Indicial(),pitchAngle=deg2rad(pitch_deg),airspeed=U)
        problem = AB.create_EigenProblem(model=model,eigenmethod=:krylovkit,nev=45,x0=x0)
        AB.solve!(problem)
        push!(solutions,problem.eigensolution)
        x0 = problem.systemArrays.x
    end
    frequencies,dampings,_ = AB.mode_tracking(solutions)
    fOsc,dOsc,_ = AB.filter_tracked_modes(AB.rads2Hz.(frequencies),dampings; fmin=1,fmax=60,maxTracks=5)
    for j in eachindex(speeds), k in axes(dOsc,1)
        dOsc[k,j] > 0 && speeds[j] > 1 && return (; speed=speeds[j],frequency=fOsc[k,j])
    end
    return (; speed=Inf,frequency=NaN)
end

"""
    pazy_flutter_sweep(n, node; pitch_deg, speeds, modes=5)

V-g sweep (frequency and real part of the eigenvalues) of the Pazy wing with the nacelle `n` (or `nothing`) at `node`, as the
AeroBeams example test/examples/eigenAeroelastic/PazyWingFlutterPitchRange.jl:
create_Pazy with Indicial strip theory at each airspeed, eigenvalues, mode
tracking, the `modes` lowest oscillatory modes, and `find_flutter` for every
onset and offset (the Pazy hump mode is unstable over a speed interval only).
The nacelle is a rigid point inertia without aerodynamic load; gravity is off
(the tunnel wing is vertical). Returns the frequencies [Hz] and damping ratios
(modes × speeds; the damping is the real part of the eigenvalue, 1/s), the tip out-of-plane displacement [% semispan] and the
onset/offset lists of `find_flutter`.
"""
function pazy_flutter_sweep(n,node; pitch_deg,speeds,modes=5)
    nElements,span,chord,referenceAxis,_ = AB.geometrical_properties_Pazy(; mesh=:nominal)
    solutions = AB.EigenSolution[]
    tipOOP = zeros(length(speeds))
    x0 = zeros(0)
    for (j,U) in enumerate(speeds)
        model = pazy_with_nacelle(n,node; aeroSolver=AB.Indicial(),pitchAngle=deg2rad(pitch_deg),airspeed=U)
        problem = AB.create_EigenProblem(model=model,eigenmethod=:krylovkit,nev=45,x0=x0)
        AB.solve!(problem)
        states = problem.loadstepHistory.states
        tipTwist = AB.twist_angle(states[end][nElements].nodal.p2_b,outputUnit=:deg)
        tipOOP[j] = -(states[end][nElements].nodal.u2[1] - chord * (1 / 2 - referenceAxis) * sind(tipTwist)) / span * 100
        push!(solutions,problem.eigensolution)
        x0 = problem.systemArrays.x
    end
    frequencies,dampings,_ = AB.mode_tracking(solutions)
    AB.rads2Hz!(frequencies)
    fOsc,dOsc,_ = AB.filter_tracked_modes(frequencies,dampings; fmin=1e-1,maxTracks=modes)
    onsetU,onsetF,onsetMode,onsetOOP,offsetU,offsetF,offsetMode,offsetOOP = AB.find_flutter(speeds,fOsc,dOsc,tipOOP)
    return (; speeds,frequencies=fOsc,dampings=dOsc,tip_oop=tipOOP,
        onset=(; speed=onsetU,frequency=onsetF,mode=onsetMode,tip_oop=onsetOOP),
        offset=(; speed=offsetU,frequency=offsetF,mode=offsetMode,tip_oop=offsetOOP))
end

"""
Houbolt–Reed blade integrals and the Rodden derivatives of a rotor at advance
ratio μ = V/(ΩR), as in dev/chang_eigenvalue/ChangEigenvalueModel.jl (local
resultant Mach number, Theodorsen lag at k = c/(2R√(0.75²+μ²))).
"""
function propeller_derivatives(r,V,Ω)
    R,c,Nb = r.R,r.chord_m,r.blades
    η0 = r.root_radius_m / R
    μ = V / (Ω * R)
    mach = V / SOUND_SPEED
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
    s = Ω * c / V
    Czθ,Cmθ,Cyθ,Cnθ = -4s * I1,-2s * J2,-4s * J1,-2s * I2
    Czq,Cmq,Cyq,Cnq = 4s * J2,-2s * I3,-4s * I2,2s * J3
    return (; Czθ,Cmθ,Cyθ,Cnθ,Czq,Cmq,Cyq,Cnq,
        Czψ=Cyθ,Cmψ=-Cnθ,Cyψ=-Czθ,Cnψ=Cmθ,Czr=Cyq,Cmr=-Cnq,Cyr=-Czq,Cnr=Cmq)
end

"""
    whirl_eigenvalues(r, n, fMount, V; damping_ratio)

Eigenvalues of the rigid nacelle on pitch/yaw springs (rigid wing), hub at
`hub_from_pivot` (negative upstream), windmilling rotor at airspeed V. Same
propeller blocks as the Chang V-g-f model: M = I_P, C = 2ζ√(I_P K) + gyroscopic
− C_a, K = K − K_a.
"""
function whirl_eigenvalues(r,n,fMount,V; damping_ratio,hub_from_pivot)
    Ω = pi * V / (r.advance_ratio * r.R)
    d = propeller_derivatives(r,V,Ω)
    R,e = r.R,hub_from_pivot
    k1,k2 = 0.5AIR_DENSITY * V^2 * pi * R^2,AIR_DENSITY * V^2 * pi * R^3
    Ka = [k2*d.Cmθ+e*k1*d.Czθ k2*d.Cmψ+e*k1*d.Czψ;
        k2*d.Cnθ-e*k1*d.Cyθ k2*d.Cnψ-e*k1*d.Cyψ]
    Ca = [k2*d.Cmθ*e/V+k2*d.Cmq*R/V+e*k1*d.Czθ*e/V+e*k1*d.Czq*R/V k2*d.Cmψ*e/V+k2*d.Cmr*R/V+e*k1*d.Czψ*e/V+e*k1*d.Czr*R/V;
        k2*d.Cnθ*e/V+k2*d.Cnq*R/V-e*k1*d.Cyθ*e/V-e*k1*d.Cyq*R/V k2*d.Cnψ*e/V+k2*d.Cnr*R/V-e*k1*d.Cyψ*e/V-e*k1*d.Cyr*R/V]
    I_P = n.pitch_yaw_inertia_kgm2
    K = I_P * (2pi * fMount)^2
    # Signed spin momentum h = -I_x Ω, as in the Chang model (Ix = -p.Ix_prop): with it
    # the unstable mode is a backward whirl. (+I_x Ω, used before 2026-12-18, made it forward.)
    h = -n.spin_inertia_kgm2 * Ω
    M = I_P * Matrix(1.0I,2,2)
    C = 2damping_ratio * sqrt(I_P * K) * Matrix(1.0I,2,2) + [0.0 -h; h 0.0] - Ca
    Kt = K * Matrix(1.0I,2,2) - Ka
    A = [zeros(2,2) I; -(M \ Kt) -(M \ C)]
    return eigvals(A)
end

"""Lowest airspeed (bisection on a grid) where an isolated whirl mode becomes unstable."""
function whirl_flutter_speed(r,n,fMount; damping_ratio,hub_from_pivot,speeds=1.0:0.5:150.0)
    unstable(V) = maximum(real,whirl_eigenvalues(r,n,fMount,V; damping_ratio,hub_from_pivot)) > 0
    previous = first(speeds)
    for V in speeds
        if unstable(V)
            a,b = previous,V
            for _ = 1:30
                m = (a + b) / 2
                unstable(m) ? (b = m) : (a = m)
            end
            λ = whirl_eigenvalues(r,n,fMount,b; damping_ratio,hub_from_pivot)
            return (; speed=b,frequency=abs(imag(λ[argmax(real.(λ))])) / 2pi)
        end
        previous = V
    end
    return (; speed=Inf,frequency=NaN)
end

"""Mount frequency (Hz) that puts the isolated whirl speed at `target` m/s."""
function mount_frequency_for_whirl(r,n,target; damping_ratio,hub_from_pivot,bounds=(2.0,400.0))
    a,b = bounds
    speed(f) = whirl_flutter_speed(r,n,f; damping_ratio,hub_from_pivot).speed
    speed(b) > target || return NaN
    for _ = 1:40
        m = sqrt(a * b)
        speed(m) > target ? (b = m) : (a = m)
    end
    return sqrt(a * b)
end
