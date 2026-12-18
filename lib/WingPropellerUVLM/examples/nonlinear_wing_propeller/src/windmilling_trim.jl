# Windmilling trim of the isolated Pazy rotor (free-wake UVLM, rigid blades, axial
# flow). Windmilling is defined by zero mean shaft torque, reached in two ways:
#   - at a set rpm, the blade angle at 0.75R (beta75, a collective pitch on the fixed
#     blade twist) that gives zero torque: the constant-rpm operation, as in Koch (DLR,
#     SciTech 2025) and in Bohnisch's trim table
#     (wing_propeller_aeroelastic/cases/data/bohnisch_tractor_trim.csv, 2,500 rpm);
#   - at a set blade angle, the rpm that gives zero torque at a set airspeed: the
#     fixed-pitch operation, which then keeps that advance ratio.
# run_windmilling_trim.jl writes the results to cases/data/pazy_windmilling_trim.csv,
# which src/PazyRotor.jl interpolates. Not part of the NonlinearWingPropeller module:
# the marching rotor is the isolated-rotor model of chang_linear_aeroelastic.

include(joinpath(@__DIR__,"..","..","chang_linear_aeroelastic","src","chang_propeller_trim.jl"))

"""
    pazy_rotor_loads(propeller, numerics, rpm, speed, beta75; density, revolutions)

Mean thrust and shaft torque of the isolated rotor of a resolved Pazy propeller at
blade angle `beta75` (deg), averaged over the last revolution, with the
coefficients CT = T/(ρn²D⁴) and CQ = Q/(ρn²D⁵). `numerics` (`pazy_rotor_numerics`)
gives the core radius, azimuth step and retained wake (whole revolutions).
"""
function pazy_rotor_loads(propeller,numerics,rpm,speed,beta75; density=1.225,revolutions=4)
    wakeRevolutions = round(Int,numerics.wake_revolutions)
    isapprox(wakeRevolutions,numerics.wake_revolutions; atol=1e-9) && wakeRevolutions >= 1 ||
        throw(ArgumentError("The trim keeps a whole number of rotor wake revolutions"))
    options = ChangWindmillingTrimOptions(;
        flow_speed_mps=speed,air_density_kgpm3=density,angle_of_attack_deg=0.0,sideslip_deg=0.0,
        propeller_radius_m=propeller.radius_m,propeller_chord_m=propeller.chord_m,
        blade_count=propeller.blades,radial_panels=propeller.radial_panels,
        chordwise_panels=propeller.chordwise_panels,azimuth_step_deg=numerics.azimuth_step_deg,
        simulated_revolutions=revolutions,averaged_revolutions=1,retained_wake_revolutions=wakeRevolutions,
        core_radius_m=numerics.core_radius_m)
    radialFraction = range(propeller.root_radius_m / propeller.radius_m,1.0; length=propeller.radial_panels + 1)
    loads = simulate_chang_propeller_rpm(rpm,options; verbose=false,
        blade_twists=collect(pazy_blade_grid_angles(propeller,radialFraction,beta75)),
        root_radius=propeller.root_radius_m)
    scale = density * (rpm / 60)^2 * (2propeller.radius_m)^4
    return (; beta75,rpm,speed,thrust_n=loads.mean_thrust_n,torque_nm=loads.mean_torque_nm,
        CT=loads.mean_thrust_n / scale,CQ=loads.mean_torque_nm / (scale * 2propeller.radius_m),
        CQ_change=loads.periodic_torque_change_nm / (scale * 2propeller.radius_m))
end

"""
    pazy_windmilling_trim(propeller, numerics, rpm, advanceRatio; tolerance=1e-6, kwargs...)

Constant rpm: zero-torque blade angle at J = V/(nD), by the secant method from the
helix angle at 0.75R, tan φ75 = J/(0.75π). Returns the last evaluation with J and φ75.
"""
function pazy_windmilling_trim(propeller,numerics,rpm,advanceRatio; tolerance=1e-6,
    maximumIterations=10,kwargs...)
    speed = advanceRatio * rpm / 60 * 2propeller.radius_m
    φ75 = helix_angle_75_deg(advanceRatio)
    a = pazy_rotor_loads(propeller,numerics,rpm,speed,φ75; kwargs...)
    b = pazy_rotor_loads(propeller,numerics,rpm,speed,φ75 + 2.0; kwargs...)
    for _ = 1:maximumIterations
        abs(b.CQ) <= tolerance && break
        next = b.beta75 - b.CQ * (b.beta75 - a.beta75) / (b.CQ - a.CQ)
        a,b = b,pazy_rotor_loads(propeller,numerics,rpm,speed,next; kwargs...)
    end
    abs(b.CQ) <= tolerance || error("Windmilling trim did not converge at J = $advanceRatio (CQ = $(b.CQ))")
    return merge(b,(; advance_ratio=advanceRatio,helix_angle_75_deg=φ75))
end

"""
    pazy_fixed_pitch_trim(propeller, numerics, beta75, speed; tolerance=1e-6, kwargs...)

Fixed pitch: the rpm of zero mean shaft torque at blade angle `beta75` and airspeed
`speed`, by the secant method on the advance ratio J = V/(nD) from the helix J of
beta75, J = 0.75π tan β75. Returns the last evaluation with the windmilling J and rpm;
the rotor then keeps that J, so its rpm is proportional to the airspeed.
"""
function pazy_fixed_pitch_trim(propeller,numerics,beta75,speed; tolerance=1e-6,maximumIterations=12,kwargs...)
    D = 2propeller.radius_m
    loads(J) = merge(pazy_rotor_loads(propeller,numerics,60speed / (J * D),speed,beta75; kwargs...),
        (; advance_ratio=J))
    J0 = 0.75pi * tand(beta75)
    a,b = loads(J0),loads(0.97J0)
    for _ = 1:maximumIterations
        abs(b.CQ) <= tolerance && break
        next = b.advance_ratio - b.CQ * (b.advance_ratio - a.advance_ratio) / (b.CQ - a.CQ)
        a,b = b,loads(next)
    end
    abs(b.CQ) <= tolerance || error("Fixed-pitch trim did not converge at beta75 = $beta75 deg (CQ = $(b.CQ))")
    return merge(b,(; helix_angle_75_deg=helix_angle_75_deg(b.advance_ratio)))
end
