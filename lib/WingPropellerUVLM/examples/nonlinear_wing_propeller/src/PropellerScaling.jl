# Similarity scaling of Xu's wing-mounted propeller, nacelle and mount to a
# smaller wing (FORMULATION.md, Section 13). Lengths scale with λL, speeds with
# λV and air density with λρ; every other factor follows from these three.

const XU_CASE_FILE = joinpath(UVLM_ROOT,"examples","wing_propeller_aeroelastic","cases","xu_case.jl")

"""
    xu_parent_data(path=XU_CASE_FILE)

Xu's wing, propeller, nacelle and flow data (V. Q. Liu Xu, *Propeller-Wing Whirl
Flutter*, TU Delft, 2020, Tables 9.1, 9.3 and 9.4), read from the Xu case of
wing_propeller_aeroelastic, so that both examples share one definition.
Lengths in m, masses in kg, first moments in kg m (negative upstream of the
pivot), inertias in kg m² about the pivot, frequencies in Hz.
"""
function xu_parent_data(path=XU_CASE_FILE)
    scope = Module(:XuParentCase)
    Base.include(scope,path)
    constructor = Base.invokelatest(getproperty,scope,:xu_case_defaults)
    case = Base.invokelatest(constructor)
    wing,propeller,nacelle,simulation = case.wing,case.propeller,case.structural,case.simulation
    return (; semispan_m=wing.semispan_m,
        mean_chord_m=(wing.root_chord_m + wing.tip_chord_m) / 2,
        radius_m=propeller.radius_m,
        root_radius_m=propeller.root_radius_m,
        blades=propeller.blades,
        blade_chord_m=propeller.blade_chord_m,
        attachment_eta=propeller.attachment_eta,
        advance_ratio=propeller.advance_ratio,
        beta75_deg=propeller.beta75_deg,
        nacelle_mass_kg=nacelle.mass_kg,
        spin_inertia_kgm2=nacelle.spin_inertia_kgm2,
        pitch_yaw_inertia_kgm2=nacelle.pitch_yaw_inertia_kgm2,
        first_moment_kgm=nacelle.pitch_yaw_first_moment_kgm,
        mounting_frequency_hz=nacelle.mounting_frequency_hz,
        damping_ratio=nacelle.damping_ratio,
        pivot_from_ea_m=nacelle.pivot_from_ea_m,
        hub_from_pivot_m=nacelle.hub_from_pivot_m,
        freestream_speed_mps=simulation.freestream_speed_mps,
        air_density_kgpm3=simulation.air_density_kgpm3)
end

"""
    scale_xu_propeller(; length_scale, velocity_scale, density_scale=1.0,
        rigid_body_correction=true, parent=xu_parent_data())

Scale Xu's propeller, nacelle and mount by the length, speed and density ratios
λL, λV and λρ (model over Xu). Returns the derived `factors`, the scaled
`propeller` and `nacelle`, the mapped `flow` and the `parent` data.

The blade count, the blade angles β(r/R), the advance ratio J and the station
η are kept. Radius, root radius, blade chord and the hub and pivot offsets scale
with λL, so the rotor speed at the mapped airspeed scales with λV/λL. Masses
scale with λρλL³, first moments with λρλL⁴, inertias with λρλL⁵, the mount
frequency with λV/λL, the mount stiffness with λρλV²λL³; ζ is unchanged.

Xu's nacelle has a transverse inertia about its centre of mass, I_P − S²/m,
below half its spin inertia I_x, which no rigid body containing the rotor can
have. `rigid_body_correction=true` raises it to I_x/2 (I_P grows by 0.5 % for
Xu's data) and keeps the mount frequency, so the stiffness grows likewise.
"""
function scale_xu_propeller(; length_scale,velocity_scale,density_scale=1.0,
    rigid_body_correction=true,parent=xu_parent_data())
    λL,λV,λρ = Float64(length_scale),Float64(velocity_scale),Float64(density_scale)
    all(x -> isfinite(x) && x > 0,(λL,λV,λρ)) ||
        throw(ArgumentError("The length, speed and density scales must be finite and positive"))
    factors = (; length=λL,velocity=λV,density=λρ,time=λL / λV,frequency=λV / λL,
        mass=λρ * λL^3,first_moment=λρ * λL^4,inertia=λρ * λL^5,
        rotational_stiffness=λρ * λV^2 * λL^3,force=λρ * λV^2 * λL^2)
    propeller = (; radius_m=λL * parent.radius_m,
        root_radius_m=λL * parent.root_radius_m,
        chord_m=λL * parent.blade_chord_m,
        blades=parent.blades,
        attachment_eta=parent.attachment_eta,
        advance_ratio=parent.advance_ratio,
        beta75_deg=parent.beta75_deg)
    mass = factors.mass * parent.nacelle_mass_kg
    firstMoment = factors.first_moment * parent.first_moment_kgm
    spinInertia = factors.inertia * parent.spin_inertia_kgm2
    pivotInertia = factors.inertia * parent.pitch_yaw_inertia_kgm2
    centreInertia = pivotInertia - firstMoment^2 / mass
    correction = rigid_body_correction ? max(0.0,spinInertia / 2 - centreInertia) : 0.0
    pivotInertia += correction
    frequency = factors.frequency * parent.mounting_frequency_hz
    stiffness = pivotInertia * (2pi * frequency)^2
    nacelle = (; mass_kg=mass,
        first_moment_kgm=firstMoment,
        pitch_yaw_inertia_kgm2=pivotInertia,
        spin_inertia_kgm2=spinInertia,
        mounting_frequency_hz=frequency,
        pitch_stiffness_nm_per_rad=stiffness,
        yaw_stiffness_nm_per_rad=stiffness,
        damping_ratio=parent.damping_ratio,
        pivot_from_ea_m=λL * parent.pivot_from_ea_m,
        hub_from_pivot_m=λL * parent.hub_from_pivot_m,
        inertia_correction_kgm2=correction)
    flow = (; freestream_speed_mps=λV * parent.freestream_speed_mps,
        air_density_kgpm3=λρ * parent.air_density_kgpm3)
    return (; factors,propeller,nacelle,flow,parent)
end

"""
    windmilling_beta75_deg(advance_ratio)

Blade angle at 0.75R of a windmilling constant-pitch rotor in the inviscid
UVLM: tan β75 = J/(0.75π). Every section of the helical blade β(r) then lies
along the undisturbed inflow, tan β = V/(Ω r), so the blades carry no mean load
and no mean shaft torque (free-wheeling rotor). Xu tabulates 35° at J = 1.96.
"""
windmilling_beta75_deg(advance_ratio) = atand(advance_ratio / (0.75pi))

"""
    propeller_similarity_groups(propeller, nacelle, flow)

Dimensionless groups of propeller whirl flutter for a rotor (`radius_m`,
`advance_ratio`), a nacelle (`mass_kg`, `first_moment_kgm`,
`pitch_yaw_inertia_kgm2`, `spin_inertia_kgm2`, `mounting_frequency_hz`,
`hub_from_pivot_m`) and a flow (`freestream_speed_mps`, `air_density_kgpm3`).
Each group is invariant under `scale_xu_propeller`.
"""
function propeller_similarity_groups(propeller,nacelle,flow)
    R,J = propeller.radius_m,propeller.advance_ratio
    V,ρ = flow.freestream_speed_mps,flow.air_density_kgpm3
    Ω = pi * V / (J * R)
    ωMount = 2pi * nacelle.mounting_frequency_hz
    return (; advance_ratio=J,
        mount_to_rotor_frequency=ωMount / Ω,
        reduced_speed=V / (ωMount * R),
        gyroscopic_ratio=nacelle.spin_inertia_kgm2 * Ω / (nacelle.pitch_yaw_inertia_kgm2 * ωMount),
        inertia_ratio=nacelle.pitch_yaw_inertia_kgm2 / (ρ * pi * R^5),
        mass_ratio=nacelle.mass_kg / (ρ * pi * R^3),
        centre_of_mass_offset=nacelle.first_moment_kgm / (nacelle.mass_kg * R),
        hub_offset=nacelle.hub_from_pivot_m / R)
end
