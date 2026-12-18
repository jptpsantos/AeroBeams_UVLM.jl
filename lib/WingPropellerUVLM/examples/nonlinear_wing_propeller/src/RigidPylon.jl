# Rigid pylon/nacelle on a pitch/yaw spring hinge (Bohnisch-type mount).
#
# The pylon, motor and rotor form ONE rigid body. It is hinged at a pivot P on
# the wing chord line, offset pivot_from_ea_m from the elastic axis, and
# restrained by pitch and yaw springs. Relative pitch/yaw are rigid rotations
# about P: the hub keeps its distance from P, so the assumed-mode arm of the
# reduced Chang support is replaced by a = 1 about the pivot.
#
# The mass blocks follow wing_propeller_aeroelastic/cases/bohnisch_case.jl:
#   relative:       I_P (pitch/yaw), S_P (first moment), I_P + e*S_P (cross)
#   wing carrier:   m, S_EA = S_P + e*m, I_EA = I_P + 2e*S_P + e^2*m
# Bohnisch's wing has no in-plane bending, so his yaw rows are zero. The
# AeroBeams wing does bend in plane; the same rigid-body values are therefore
# used for yaw (axisymmetric nacelle), as in the Chang reduced support.
# The gyroscopic terms are those of ReducedRotor (exact H = -h*R_rel*e_x).
# Chang: the body comes from config.rigid_pylon. Pazy: from config.nacelle,
# Xu's nacelle scaled (FORMULATION.md §13.4). Xu and Bohnisch: from the mount
# of their linear case files (FORMULATION.md §14).

"""Rigid-body blocks about the pivot and the elastic axis (lengths in U x, + downstream)."""
function _rigid_pylon_body(e,hubFromPivot,mass,firstMoment,inertia,Kθ,Kψ,ζ)
    mass > 0 && inertia > 0 || throw(ArgumentError("Rigid pylon mass and inertia must be positive"))
    inertia * mass >= firstMoment^2 * (1 - 1e-12) ||
        throw(ArgumentError("Rigid pylon inertia is smaller than its first moment allows"))
    Kθ > 0 && Kψ > 0 || throw(ArgumentError("Rigid pylon spring stiffnesses must be positive"))
    isfinite(ζ) && ζ >= 0 || throw(ArgumentError("Rigid pylon damping ratio must be nonnegative"))
    return (; pivot_from_ea=e,hub_from_pivot=hubFromPivot,mass,first_moment=firstMoment,
        inertia,cross_inertia=inertia + e * firstMoment,
        wing_first_moment=firstMoment + e * mass,
        wing_inertia=inertia + 2e * firstMoment + e^2 * mass,
        pitch_stiffness=Kθ,yaw_stiffness=Kψ,damping_ratio=ζ)
end

"""Rigid-pylon properties of the Pazy nacelle: `config.nacelle`, resolved."""
function rigid_pylon_properties(reference::PazyReferenceModel,settings=nothing)
    isnothing(settings) || throw(ArgumentError("Set the Pazy nacelle in config.nacelle"))
    n = reference.config.nacelle
    return _rigid_pylon_body(n.pivot_from_ea_m,n.hub_from_pivot_m,n.mass_kg,n.first_moment_kgm,
        n.pitch_yaw_inertia_kgm2,n.pitch_stiffness_nm_per_rad,n.yaw_stiffness_nm_per_rad,n.damping_ratio)
end

"""Resolved rigid-pylon properties for one Chang installation (`config.rigid_pylon`)."""
function rigid_pylon_properties(reference::Chang.ChangReferenceModel,settings)
    p = reference.parameters
    L = Float64(p.L_pylon)
    mRotor = Float64(p.Nb_prop * reference.config.structural.blade_mass_kg)
    mPylon = Float64(p.mP_prop) - mRotor
    e = Float64(settings.pivot_from_ea_m)
    hubFromPivot = isnothing(settings.hub_from_pivot_m) ? -L - e : Float64(settings.hub_from_pivot_m)
    # Default body: Chang's uniform pylon from the elastic axis to the hub plus
    # the rotor point mass, referred to the pivot (x_P = x_EA - e).
    if isnothing(settings.mass_kg)
        mass = mRotor + mPylon
        firstMoment = mRotor * (-L - e) + mPylon * (-L / 2 - e)
        inertia = mRotor * (L + e)^2 + mPylon * (L^2 / 3 + L * e + e^2)
    else
        mass = Float64(settings.mass_kg)
        firstMoment = Float64(settings.first_moment_kgm)
        inertia = Float64(settings.transverse_inertia_kgm2)
    end
    isnothing(settings.transverse_inertia_kgm2) || (inertia = Float64(settings.transverse_inertia_kgm2))
    mass > 0 && inertia > 0 || throw(ArgumentError("Rigid pylon mass and inertia must be positive"))
    ωθ = 2pi * reference.config.structural.pitch_frequency_hz
    ωψ = 2pi * reference.config.structural.yaw_frequency_hz
    # nothing: keep Chang's uncoupled mount frequencies with the rigid inertia.
    Kθ = isnothing(settings.pitch_stiffness_nm_per_rad) ? inertia * ωθ^2 :
         Float64(settings.pitch_stiffness_nm_per_rad)
    Kψ = isnothing(settings.yaw_stiffness_nm_per_rad) ? inertia * ωψ^2 :
         Float64(settings.yaw_stiffness_nm_per_rad)
    return _rigid_pylon_body(e,hubFromPivot,mass,firstMoment,inertia,Kθ,Kψ,Float64(settings.damping_ratio))
end

"""Rigid-pylon properties of a Xu or Bohnisch case: the mount of its linear case
file (`structural` group), whose wing blocks are checked against the rigid body."""
function rigid_pylon_properties(reference::LinearCaseReferenceModel,settings=nothing)
    isnothing(settings) || throw(ArgumentError("Set the $(reference.config.model) mount in config.structural"))
    rotor = first(reference.case.propellers)
    aerodynamic = reference.case.aerodynamic
    e = get(aerodynamic,:pivot_offset,SVector(0.0,0.0,0.0))[1]
    h = get(aerodynamic,:hub_offset,SVector(0.0,0.0,0.0))[1]
    rotor.pitch_inertia == rotor.yaw_inertia ||
        throw(ArgumentError("The rigid pylon needs equal pitch and yaw inertias"))
    q = _rigid_pylon_body(e,h,rotor.mass,rotor.pitch_first_moment,rotor.pitch_inertia,
        rotor.pitch_stiffness,rotor.yaw_stiffness,rotor.damping_ratio)
    # The linear case gives the same rigid body about the elastic axis.
    for (linear,rigid) in ((rotor.pitch_cross_inertia,q.cross_inertia),
        (rotor.wing_pitch_first_moment,q.wing_first_moment),(rotor.wing_pitch_inertia,q.wing_inertia))
        isapprox(linear,rigid; rtol=1e-12,atol=1e-12 * q.inertia) || throw(ArgumentError(
            "The $(reference.config.model) mount is not one rigid body about the pivot"))
    end
    return q
end

_with_aerodynamic_options(r::LinearCaseReferenceModel,options) =
    LinearCaseReferenceModel(r.config,r.parameters,options,r.settings,r.case)
_with_aerodynamic_options(r::Chang.ChangReferenceModel,options) =
    Chang.ChangReferenceModel(r.config,r.parameters,r.structural,options)
_with_aerodynamic_options(r::PazyReferenceModel,options) = PazyReferenceModel(r.config,r.parameters,options)

"""Reference model whose aerodynamic geometry rotates the hub rigidly about the pivot."""
function rigid_pylon_reference(reference,settings)
    q = rigid_pylon_properties(reference,settings)
    # coupled_grids: center = pivot + D*(physical - modal), hub = center + D*R_rel*modal.
    options = merge(reference.aerodynamic_options,(;
        physical_hub_center_A=SVector(q.pivot_from_ea + q.hub_from_pivot,0.0,0.0),
        load_center_A=SVector(q.hub_from_pivot,0.0,0.0)))
    return _with_aerodynamic_options(reference,options)
end

"""Rigid-pylon component in the ReducedRotor form (same mechanics and gyro terms)."""
function rigid_pylon_rotor(reference,ip::Integer,settings; spin_scale::Real=1.0)
    p = reference.parameters
    1 <= ip <= p.Npropellers || throw(ArgumentError("invalid propeller index $ip"))
    q = rigid_pylon_properties(reference,settings)
    # Chang structural axes S=[span, downstream, down]; see ReducedRotor.
    A = zeros(6,6)
    A[1,1] = A[2,2] = A[3,3] = q.mass
    A[3,4] = A[4,3] = q.wing_first_moment
    A[1,6] = A[6,1] = -q.wing_first_moment
    A[4,4] = A[6,6] = q.wing_inertia
    B = [0.0 0.0 q.first_moment q.cross_inertia 0.0 0.0;
        -q.first_moment 0.0 0.0 0.0 0.0 q.cross_inertia]
    Mη = [q.inertia 0.0; 0.0 q.inertia]
    R_U_S = [0.0 1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 -1.0]
    Q = zeros(8,8)
    Q[1:3,1:3] .= R_U_S
    Q[4:6,4:6] .= R_U_S
    Q[7:8,7:8] .= Matrix{Float64}(I,2,2)
    M0 = Q * [A B'; B Mη] * Q'
    K = [q.pitch_stiffness 0.0; 0.0 q.yaw_stiffness]
    D = 2q.damping_ratio .* sqrt.(Mη .* K)
    C = M0[1:3,4:6]
    c0 = [C[2,3],C[3,1],C[1,2]] / q.mass
    cm_modes = M0[1:3,7:8] / q.mass
    return ReducedRotor(M0,K,D,q.mass,c0,cm_modes,
        Float64(spin_scale * p.Ix_prop * p.Ω),Int(p.prop_attach_nodes[ip]),Int(ip))
end
