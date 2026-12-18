# Rotor of the Pazy case: blade shape, windmilling blade angle, rotor speed and nacelle.
#
# Three blade designs:
#   :bohnisch_blade  Bohnisch's blade (wing_propeller_aeroelastic/cases/bohnisch_case.jl)
#                    on a 6 in rotor: constant chord c/R = 0.3 and the piecewise-linear
#                    twist of WingPropellerUVLM.get_twist_deg (zero at 0.75R, -30 deg
#                    per unit r/R outboard of 0.2R), any number of blades. Research
#                    benchmark (configuration A).
#   :practical_blade a 6 in fixed-pitch rotor in the range of small commercial propellers
#                    (configuration B): 3 blades, constant chord c/R = 0.17, root 0.15R
#                    and a helical blade of geometric pitch P/D (tan(beta) r = P/(2π)).
#   :xu_scaled       Xu's rotor scaled to the Pazy (PropellerScaling.jl): constant
#                    geometric pitch through beta75, tan(beta) r = constant.
# Two ways to run a windmilling rotor:
#   :constant_rpm    constant-speed propeller (Bohnisch, 2,500 rpm): the rpm is held and
#                    beta75 (a collective pitch added to the fixed blade twist) is the
#                    blade angle of zero mean shaft torque at each airspeed, so J grows
#                    with the airspeed.
#   :constant_pitch  fixed-pitch propeller (Xu, Chang): beta75 is held and the rotor
#                    windmills at the advance ratio of zero torque, J0; J0 and beta75 stay
#                    constant and the rpm is proportional to the airspeed.
# The zero-torque blade angle of :bohnisch_blade and :practical_blade comes from the
# isolated free-wake UVLM rotor (cases/data/pazy_windmilling_trim.csv,
# run_windmilling_trim.jl). The ideal helical blade of :xu_scaled carries no load at
# tan(beta75) = J/(0.75π).

const PAZY_TRIM_CSV = joinpath(@__DIR__,"..","cases","data","pazy_windmilling_trim.csv")

"""Data of the Bohnisch-type 6 in rotor: radius, blade root, chord and blade count."""
const PAZY_BOHNISCH_BLADE = (; radius_m=3 * 0.0254,root_fraction=0.2,chord_over_radius=0.3,blades=4)

"""
Data of the practical 6 in rotor (configuration B). The chord c/R = 0.17 at 0.75R is
that of measured small propellers (c/R = 0.165-0.23 in the UIUC propeller geometry
files; APC 6x4E, 6x6E and 6x4.2E-3, c/R about 0.14-0.15; Mair's and Chang's rotor
0.171), root 0.15R (hub and spinner). The geometric pitch P/D = 2.0 (a 6x12 in
propeller, as APC 5x11E and 7x15E, P/D 2.2 and 2.1) makes the fixed-pitch rotor
windmill near 8,000 rpm at 40 m/s. Rotor mass 5.5 g (APC 6x4.2E-3, 3 blades: 5.2 g)
with I_x = 0.21 m R² (APC inertia files: 0.14-0.21 m R² for tapered blades with a hub).
"""
const PAZY_PRACTICAL_BLADE = (; radius_m=3 * 0.0254,root_fraction=0.15,chord_over_radius=0.17,blades=3,
    pitch_over_diameter=2.0,rotor_mass_kg=0.0055,spin_inertia_coefficient=0.21)

"""Bohnisch's rotor and motor (bohnisch_case.jl group 8): radius, masses and positions from the pivot."""
const BOHNISCH_NACELLE = (; radius_m=0.9,rotor_mass_kg=8.8,motor_mass_kg=25.0,rotor_cg_from_pivot_m=-0.4,
    motor_cg_from_pivot_m=-0.3)

"""
Parts of the component nacelle (dev/pazy_propeller study, README part 2). Positions
along the flow, + downstream: from the hub (motor, mount, bearing hub) or from the
elastic axis (pivot flexure). The motor is a 2204-class outrunner; its bell turns with
the rotor and adds about 1e-6 kg m² of spin inertia (an estimate: half the motor mass
on a 15 mm radius bell, not a measured value).
"""
const PAZY_NACELLE_PARTS = (;
    motor_mass_kg=0.023,motor_from_hub_m=0.014,motor_transverse_inertia_kgm2=1.5e-6,motor_bell_spin_inertia_kgm2=1.0e-6,
    motor_mount_mass_kg=0.003,motor_mount_from_hub_m=0.025,
    powered_fairing_mass_kg=0.006,powered_fairing_end_from_hub_m=0.03,
    bearing_hub_mass_kg=0.008,bearing_hub_from_hub_m=0.008,bearing_hub_transverse_inertia_kgm2=2e-7,
    bearing_hub_spin_inertia_kgm2=1e-7,
    unpowered_fairing_mass_kg=0.004,unpowered_fairing_end_from_hub_m=0.015,fairing_length_m=0.06,
    flexure_mass_kg=0.004,flexure_from_ea_m=-0.02)

"""
    bohnisch_nacelle(radius; rotor_mass_kg, motor_mass_kg, hub_from_pivot_m, motor_cg_from_pivot_m)

Rigid nacelle of a rotor and a motor, as Bohnisch's (bohnisch_case.jl): point masses on
the shaft, the rotor at the hub. The rotor spin inertia is that of its blades as slender
rods from the axis, I_x = m_rotor R²/3 (Bohnisch: 8.8 kg × 0.9² m²/3 = 2.376 kg m², tabulated
2.38), and its diametral inertia I_x/2. About the pivot

    S = m_rotor x_rotor + m_motor x_motor,
    I_P = I_x/2 + m_rotor x_rotor² + m_motor x_motor²

(Bohnisch: 1.188 + 1.408 + 2.25 = 4.846 kg m², tabulated 4.85). A mass left as `nothing`
is Bohnisch's scaled by (R/0.9 m)³, the same material at the size of the rotor; a motor
position left as `nothing` keeps Bohnisch's ratio 0.3/0.4 of the hub distance.
"""
function bohnisch_nacelle(radius; rotor_mass_kg=nothing,motor_mass_kg=nothing,hub_from_pivot_m,
    motor_cg_from_pivot_m=nothing)
    b = BOHNISCH_NACELLE
    massScale = (radius / b.radius_m)^3
    mRotor = Float64(something(rotor_mass_kg,b.rotor_mass_kg * massScale))
    mMotor = Float64(something(motor_mass_kg,b.motor_mass_kg * massScale))
    xRotor = Float64(hub_from_pivot_m)
    xMotor = Float64(something(motor_cg_from_pivot_m,b.motor_cg_from_pivot_m / b.rotor_cg_from_pivot_m * xRotor))
    spin = mRotor * radius^2 / 3
    return (; rotor_mass_kg=mRotor,motor_mass_kg=mMotor,motor_cg_from_pivot_m=xMotor,
        mass_kg=mRotor + mMotor,first_moment_kgm=mRotor * xRotor + mMotor * xMotor,
        pitch_yaw_inertia_kgm2=spin / 2 + mRotor * xRotor^2 + mMotor * xMotor^2,
        spin_inertia_kgm2=spin,hub_from_pivot_m=xRotor)
end

"""
    component_nacelle(radius; drive, rotor_mass_kg, rotor_spin_inertia_kgm2, motor_mass_kg,
        motor_cg_from_pivot_m, hub_from_pivot_m, pivot_from_ea_m, leading_edge_from_ea_m)

Rigid nacelle built from point components (dev/pazy_propeller, `powered_nacelle` and
`windmilling_nacelle`), each with its own transverse and spin inertia:

- `drive = :powered`: rotor, 2204-class motor (its bell spins with the rotor), motor
  mount, fairing from the hub to the leading edge, moving part of the pivot flexure;
- `drive = :unpowered`: rotor on a bearing hub and shaft, fairing and flexure.

The rotor (mass m, spin inertia I_x) has diametral inertia I_x/2. About the pivot

    S = Σ m_k x_k,   I_P = Σ (J_k + m_k x_k²),   I_x = Σ spin_k.

`nothing` takes the practical rotor's 5.5 g and 0.21 m R², and the parts of
`PAZY_NACELLE_PARTS`. Returns the totals and the list of components.
"""
function component_nacelle(radius; drive=:powered,rotor_mass_kg=nothing,rotor_spin_inertia_kgm2=nothing,
    motor_mass_kg=nothing,motor_cg_from_pivot_m=nothing,hub_from_pivot_m,pivot_from_ea_m,leading_edge_from_ea_m)
    drive in (:powered,:unpowered) || throw(ArgumentError("nacelle.drive must be :powered or :unpowered"))
    b,q = PAZY_PRACTICAL_BLADE,PAZY_NACELLE_PARTS
    mRotor = Float64(something(rotor_mass_kg,b.rotor_mass_kg))
    spinRotor = Float64(something(rotor_spin_inertia_kgm2,b.spin_inertia_coefficient * mRotor * radius^2))
    xHub = Float64(hub_from_pivot_m)
    e = Float64(pivot_from_ea_m)
    xLE = Float64(leading_edge_from_ea_m) - e # Leading edge from the pivot.
    part(name,mass,x; transverse=0.0,spin=0.0) = (; name,mass_kg=mass,x_from_pivot_m=x,
        transverse_inertia_kgm2=transverse,spin_inertia_kgm2=spin)
    fairing(mass,endFromHub) = part("fairing",mass,(xHub + endFromHub + xLE) / 2;
        transverse=mass * q.fairing_length_m^2 / 12)
    flexure = part("pivot flexure, moving part",q.flexure_mass_kg,q.flexure_from_ea_m - e)
    rotor = part("rotor",mRotor,xHub; transverse=spinRotor / 2,spin=spinRotor)
    if drive == :powered
        mMotor = Float64(something(motor_mass_kg,q.motor_mass_kg))
        xMotor = Float64(something(motor_cg_from_pivot_m,xHub + q.motor_from_hub_m))
        parts = [rotor,
            part("motor (2204 class)",mMotor,xMotor; transverse=q.motor_transverse_inertia_kgm2,
                spin=q.motor_bell_spin_inertia_kgm2),
            part("motor mount",q.motor_mount_mass_kg,xHub + q.motor_mount_from_hub_m),
            fairing(q.powered_fairing_mass_kg,q.powered_fairing_end_from_hub_m),flexure]
    else
        isnothing(motor_mass_kg) || throw(ArgumentError("An unpowered nacelle has no motor (motor_mass_kg)"))
        mMotor,xMotor = 0.0,nothing
        parts = [rotor,
            part("bearing hub and shaft",q.bearing_hub_mass_kg,xHub + q.bearing_hub_from_hub_m;
                transverse=q.bearing_hub_transverse_inertia_kgm2,spin=q.bearing_hub_spin_inertia_kgm2),
            fairing(q.unpowered_fairing_mass_kg,q.unpowered_fairing_end_from_hub_m),flexure]
    end
    return (; rotor_mass_kg=mRotor,motor_mass_kg=mMotor,motor_cg_from_pivot_m=xMotor,
        mass_kg=sum(c.mass_kg for c in parts),first_moment_kgm=sum(c.mass_kg * c.x_from_pivot_m for c in parts),
        pitch_yaw_inertia_kgm2=sum(c.transverse_inertia_kgm2 + c.mass_kg * c.x_from_pivot_m^2 for c in parts),
        spin_inertia_kgm2=sum(c.spin_inertia_kgm2 for c in parts),hub_from_pivot_m=xHub,components=parts)
end

"""Helix angle (deg) of the undisturbed inflow at 0.75R: tan φ75 = J/(0.75π)."""
helix_angle_75_deg(advanceRatio) = atand(advanceRatio / (0.75pi))

"""Blade angle (deg) at 0.75R of the practical blade without collective pitch: the helix of its P/D."""
practical_design_beta75_deg(propeller) = helix_angle_75_deg(propeller.pitch_over_diameter)

"""
    pazy_blade_grid_angles(propeller, radialFraction, beta75)

UVLM grid angles (rad) of the blade nodes at the radial fractions r/R for the blade
angle `beta75` (deg, from the rotor plane) at 0.75R. The grid measures the chord
from the rotor axis: grid angle = blade angle - 90 deg.
"""
function pazy_blade_grid_angles(propeller,radialFraction,beta75)
    x = collect(Float64,radialFraction)
    design = propeller.design
    # Bohnisch's twist is zero at 0.75R, so beta75 is a collective offset (bohnisch_case.jl).
    design == :bohnisch_blade && return deg2rad.(UVLM.get_twist_deg.(x) .+ (beta75 - 90))
    # Fixed helical blade of pitch P/D, turned by the collective beta75 - beta75(P/D).
    if design == :practical_blade
        collective = beta75 - practical_design_beta75_deg(propeller)
        return deg2rad.(atand.(propeller.pitch_over_diameter ./ (pi .* x)) .+ (collective - 90))
    end
    # Constant geometric pitch through beta75 (Xu): tan(beta) r = constant.
    design == :xu_scaled && return atan.(0.75 * tan(deg2rad(beta75)) ./ x) .- pi / 2
    throw(ArgumentError("propeller.design must be :bohnisch_blade, :practical_blade or :xu_scaled"))
end

"""
    pazy_rotor_numerics(coreRadius, azimuthStep, propellerWakeRows)

Discretization of the rotor that the windmilling trim depends on: core radius (m),
azimuth step (deg) and retained rotor wake (revolutions).
"""
pazy_rotor_numerics(coreRadius,azimuthStep,propellerWakeRows) = (; core_radius_m=Float64(coreRadius),
    azimuth_step_deg=Float64(azimuthStep),wake_revolutions=propellerWakeRows * azimuthStep / 360)

"""Rotor numerics of a resolved Pazy configuration (`resolve_pazy_config`)."""
pazy_rotor_numerics(config) = pazy_rotor_numerics(config.aerodynamic.core_radius_m,
    config.simulation.azimuth_step_deg,config.wake.maximum_rows_propeller)

"""Data that select a row set of the windmilling trim table: blade, panels and rotor numerics."""
function pazy_trim_key(propeller,numerics)
    R = propeller.radius_m
    pitch = propeller.design == :practical_blade ? Float64(propeller.pitch_over_diameter) : 0.0
    return (; design=String(propeller.design),blades=propeller.blades,chord_over_radius=propeller.chord_m / R,
        root_fraction=propeller.root_radius_m / R,pitch_over_diameter=pitch,radial_panels=propeller.radial_panels,
        chordwise_panels=propeller.chordwise_panels,core_over_chord=numerics.core_radius_m / propeller.chord_m,
        azimuth_step_deg=numerics.azimuth_step_deg,wake_revolutions=numerics.wake_revolutions)
end

const PAZY_TRIM_HEADER = ["design","blades","chord_over_radius","root_fraction","pitch_over_diameter",
    "radial_panels","chordwise_panels","core_over_chord","azimuth_step_deg","wake_revolutions",
    "advance_ratio","beta75_deg","helix_angle_75_deg","CT","CQ"]
const _TRIM_KEY_COLUMNS = (:design,:blades,:chord_over_radius,:root_fraction,:pitch_over_diameter,:radial_panels,
    :chordwise_panels,:core_over_chord,:azimuth_step_deg,:wake_revolutions)

"""True when row `i` of the trim table `data` (columns `PAZY_TRIM_HEADER`) belongs to the rotor `key`."""
function pazy_trim_row_matches(data,header,i,key)
    column(name) = findfirst(==(String(name)),vec(String.(header)))
    return all(_TRIM_KEY_COLUMNS) do name
        value = data[i,column(name)]
        name == :design ? String(value) == getproperty(key,name) :
        isapprox(Float64(value),Float64(getproperty(key,name)); rtol=1e-6)
    end
end

"""
    pazy_windmilling_table(key; path=PAZY_TRIM_CSV)

Rows (advance ratio, beta75) of the trim table computed for the rotor `key`
(`pazy_trim_key`), sorted by advance ratio. Throws if the table has no rows
for that rotor: run run_windmilling_trim.jl for it, or give beta75_deg.
"""
function pazy_windmilling_table(key; path=PAZY_TRIM_CSV)
    # Read once per file version: the whirl screening evaluates the table many times.
    stamp = (abspath(path),isfile(path) ? mtime(path) : 0.0,key)
    haskey(_TRIM_TABLE_CACHE,stamp) && return copy(_TRIM_TABLE_CACHE[stamp])
    rows = _read_windmilling_table(key,path)
    _TRIM_TABLE_CACHE[stamp] = copy(rows)
    return rows
end

const _TRIM_TABLE_CACHE = Dict{Any,Vector{NamedTuple{(:advance_ratio,:beta75_deg),Tuple{Float64,Float64}}}}()

function _read_windmilling_table(key,path)
    data,header = isfile(path) ? readdlm(path,',',Any; header=true) : (Matrix{Any}(undef,0,0),Any[])
    column(name) = findfirst(==(String(name)),vec(String.(header)))
    rows = NamedTuple{(:advance_ratio,:beta75_deg),Tuple{Float64,Float64}}[]
    for i in axes(data,1)
        pazy_trim_row_matches(data,header,i,key) && push!(rows,(; advance_ratio=Float64(data[i,column(:advance_ratio)]),
            beta75_deg=Float64(data[i,column(:beta75_deg)])))
    end
    length(rows) >= 2 || throw(ArgumentError(
        "No windmilling trim of the Pazy rotor $(key) in $path. Run run_windmilling_trim.jl " *
        "with this rotor and discretization, or give propeller.beta75_deg (and advance_ratio for :constant_pitch)."))
    sort!(rows; by=r -> r.advance_ratio)
    return rows
end

# Segment i of increasing x that holds value, inside the tabulated range.
function _segment(x,value,what)
    first(x) <= value <= last(x) || throw(ArgumentError(
        "$what $(round(value; digits=4)) is outside the windmilling trim table " *
        "($(first(x)) to $(last(x))); extend it with run_windmilling_trim.jl"))
    return clamp(searchsortedlast(x,value),1,length(x) - 1)
end

# Offset of the zero-torque blade angle from the helix angle, δ = beta75 - φ75(J),
# interpolated linearly in J. The helix angle carries the curvature of beta75(J), so
# beta75 = φ75(J) + δ(J) follows the table closely between its rows.
function _trim_offsets(rows)
    J = getproperty.(rows,:advance_ratio)
    return J,getproperty.(rows,:beta75_deg) .- helix_angle_75_deg.(J)
end

"""Zero-torque blade angle beta75 (deg) of the rotor at advance ratio J = V/(nD)."""
function windmilling_beta75_deg(propeller,numerics,advanceRatio)
    propeller.design == :xu_scaled && return windmilling_beta75_deg(advanceRatio)
    J,δ = _trim_offsets(pazy_windmilling_table(pazy_trim_key(propeller,numerics)))
    i = _segment(J,advanceRatio,"Advance ratio")
    return helix_angle_75_deg(advanceRatio) + δ[i] + (δ[i+1] - δ[i]) * (advanceRatio - J[i]) / (J[i+1] - J[i])
end

"""
Advance ratio J = V/(nD) at which the rotor windmills (zero torque) with blade angle
beta75: the inverse of `windmilling_beta75_deg`, by bisection inside a table segment.
"""
function windmilling_advance_ratio(propeller,numerics,beta75)
    propeller.design == :xu_scaled && return 0.75pi * tand(beta75)
    rows = pazy_windmilling_table(pazy_trim_key(propeller,numerics))
    β = getproperty.(rows,:beta75_deg)
    issorted(β) || error("The windmilling blade angle must grow with the advance ratio")
    i = _segment(β,beta75,"Blade angle")
    J = getproperty.(rows,:advance_ratio)
    a,b = J[i],J[i+1]
    for _ = 1:60
        m = (a + b) / 2
        windmilling_beta75_deg(propeller,numerics,m) < beta75 ? (a = m) : (b = m)
    end
    return (a + b) / 2
end

"""
    pazy_operating_point(propeller, numerics, speed)

Rotor speed Ω (rad/s), advance ratio J = V/(nD) and blade angle beta75 (deg) at the
airspeed, from `propeller.operation`.
"""
function pazy_operating_point(propeller,numerics,speed)
    D = 2propeller.radius_m
    if propeller.operation == :constant_rpm
        n = propeller.rpm / 60
        J = speed / (n * D)
        β75 = isnothing(propeller.beta75_deg) ? windmilling_beta75_deg(propeller,numerics,J) :
              propeller.beta75_deg
    elseif propeller.operation == :constant_pitch
        β75 = propeller.beta75_deg
        J = isnothing(propeller.advance_ratio) ? windmilling_advance_ratio(propeller,numerics,β75) :
            propeller.advance_ratio
        n = speed / (J * D)
    else
        throw(ArgumentError("propeller.operation must be :constant_rpm or :constant_pitch"))
    end
    return (; Ω=2pi * n,rpm=60n,advance_ratio=J,beta75_deg=Float64(β75))
end

"""
Default pitch and yaw stiffness of the Pazy mount, N m/rad, for each rotor design. With
the default nacelle and operation of the design, the isolated whirl screening
(src/WhirlScreening.jl) puts whirl flutter at 90 m/s, 5–10 % above the main flutter speed
of the Pazy wing with the nacelle (about 85 m/s, strip theory), so that whirl flutter
remains a further instability of the wing study: benchmark at constant rpm 4.72 N m/rad
(31.5 Hz), practical rotor at constant pitch 9.91 N m/rad (33.7 Hz). README.md, "Mount
stiffness", lists the whirl speed of each stiffness. The Xu-scaled nacelle keeps Xu's
mount, scaled (39.9 Hz).
"""
const PAZY_MOUNT_STIFFNESS_NM_PER_RAD = (bohnisch_blade=4.72,practical_blade=9.91)
