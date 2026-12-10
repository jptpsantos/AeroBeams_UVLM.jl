# Isolated rigid-rotor shaft trim using the wing-propeller case definitions.
# Run with: julia --project=lib/WingPropellerUVLM <this file> <case> [thrust N] [speed m/s]

include(joinpath(@__DIR__,"src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic
using WingPropellerUVLM: propeller_angular_speed
include(joinpath(@__DIR__,"..","chang_linear_aeroelastic","src","chang_propeller_trim.jl"))

"""Xu's flat-blade windmilling benchmark, with 12 radial and 5 chordwise panels."""
xu_trim_case() = create_Xu(; propeller_flat_pitch=true,propeller_radial_panels=12,
    propeller_chordwise_panels=5)

"""
    trim_propeller(case; condition, target_thrust_n=nothing, assumption, ...)

Trim one isolated rotor at the case freestream and density. Windmilling balances
mean aerodynamic shaft torque. Thrusting sets mean thrust per rotor, positive
upstream, and reports the required motor torque for the prescribed spin.

With `:constant_rpm` or `:constant_advance_ratio`, `bracket` spans collective
offsets in degrees from the case geometry. With `:constant_pitch`, it spans positive RPM. The fixed
quantity defaults to the case value. The returned rotor can replace the
selected rotor in `case.propellers` at the same operating point.
"""
function trim_propeller(
    case;
    condition::Symbol,
    target_thrust_n=nothing,
    propeller_index::Integer=1,
    assumption::Symbol=get(case.propellers[propeller_index],:trim_assumption,
        case.propellers[propeller_index].speed_model == :fixed_rpm ? :constant_rpm : :constant_pitch),
    bracket=nothing,
    azimuth_step_deg::Real=5.0,
    simulated_revolutions::Integer=4,
    averaged_revolutions::Integer=1,
    retained_wake_revolutions::Integer=1,
    torque_tolerance_nm::Real=0.25,
    thrust_tolerance_n::Real=1.0,
    maximum_iterations::Integer=25
)
    condition in (:windmilling,:thrusting) ||
        throw(ArgumentError("condition must be :windmilling or :thrusting"))
    assumption in (:constant_rpm,:constant_advance_ratio,:constant_pitch) ||
        throw(ArgumentError("assumption must be :constant_rpm, :constant_advance_ratio, or :constant_pitch"))
    if condition == :thrusting
        target_thrust_n isa Real && isfinite(target_thrust_n) && target_thrust_n > 0 ||
            throw(ArgumentError("thrusting trim requires a finite positive target_thrust_n"))
    end
    rotor = case.propellers[propeller_index]
    operating = case.operating_condition
    referenceRPM = propeller_angular_speed(rotor,operating) * 60 / (2pi)
    referenceRPM > 0 || throw(ArgumentError("trim requires positive reference RPM"))
    solvePitch = assumption != :constant_pitch
    lower,upper = something(bracket,solvePitch ? (-30.0,30.0) : (0.5referenceRPM,1.8referenceRPM))
    isfinite(lower) && isfinite(upper) && lower < upper && (solvePitch || lower > 0) ||
        throw(ArgumentError("trim bracket must be finite and increasing, with positive RPM bounds"))
    tolerance = condition == :windmilling ? torque_tolerance_nm : thrust_tolerance_n
    isfinite(tolerance) && tolerance > 0 && maximum_iterations > 0 ||
        throw(ArgumentError("trim tolerance and maximum_iterations must be positive"))

    options = ChangWindmillingTrimOptions(;
        flow_speed_mps=operating.freestream_speed,
        air_density_kgpm3=operating.air_density,
        angle_of_attack_deg=rad2deg(operating.angle_of_attack),
        sideslip_deg=rad2deg(operating.sideslip),
        propeller_radius_m=rotor.radius,
        propeller_chord_m=rotor.blade_chord,
        blade_count=rotor.blades,
        radial_panels=rotor.radial_panels,
        chordwise_panels=rotor.chordwise_panels,
        azimuth_step_deg,
        simulated_revolutions,
        averaged_revolutions,
        retained_wake_revolutions,
        vortex_core_span_fraction=0.05,
        vortex_core_chord_fraction=0.02
    )
    function evaluate(control)
        rpm = solvePitch ? referenceRPM : control
        pitchOffset = solvePitch ? control : 0.0
        bladeTwists = rotor.blade_twists .+ deg2rad(pitchOffset)
        loads = simulate_chang_propeller_rpm(rpm,options;
            blade_twists=bladeTwists,root_radius=get(rotor,:root_radius,0.0),verbose=false)
        residual = condition == :windmilling ? loads.mean_torque_nm :
                   loads.mean_thrust_n - target_thrust_n
        all(isfinite,(loads.mean_thrust_n,loads.mean_torque_nm,residual)) ||
            error("Nonfinite shaft loads at trim control $control")
        return (; control,pitchOffset,bladeTwists,loads,residual)
    end

    left,right = evaluate(lower),evaluate(upper)
    best = abs(left.residual) <= abs(right.residual) ? left : right
    if abs(best.residual) > tolerance
        _opposite_sign_or_zero(left.residual,right.residual) || throw(ArgumentError(
            "$condition trim is outside the bracket ($lower, $upper) or has no sign change " *
            "(endpoint residuals $(left.residual), $(right.residual))."
        ))
        for _ = 1:maximum_iterations
            width = right.control - left.control
            trialControl = left.control - left.residual * width / (right.residual - left.residual)
            if !(left.control + 0.1width < trialControl < right.control - 0.1width)
                trialControl = (left.control + right.control) / 2
            end
            trial = evaluate(trialControl)
            abs(trial.residual) < abs(best.residual) && (best = trial)
            abs(best.residual) <= tolerance && break
            if _opposite_sign_or_zero(left.residual,trial.residual)
                right = trial
            else
                left = trial
            end
        end
    end
    abs(best.residual) <= tolerance || error(
        "$condition trim exceeded the iteration limit (residual $(best.residual), tolerance $tolerance)"
    )

    loads = best.loads
    advanceRatio = assumption == :constant_advance_ratio && rotor.speed_model == :constant_advance_ratio ?
                   rotor.advance_ratio : loads.advance_ratio
    speedLaw = assumption == :constant_rpm ? (; speed_model=:fixed_rpm,rpm=loads.rpm) :
               (; speed_model=:constant_advance_ratio,advance_ratio=advanceRatio)
    trimmedRotor = merge(rotor,speedLaw,(; blade_twists=best.bladeTwists))
    if hasproperty(rotor,:beta75_deg)
        trimmedRotor = merge(trimmedRotor,(; beta75_deg=rotor.beta75_deg + best.pitchOffset))
    end
    # The aerodynamic moment is about +x, and positive RPM spins about -x.
    motorTorque = loads.mean_torque_nm
    periodicChange = condition == :windmilling ? loads.periodic_torque_change_nm :
                     loads.periodic_thrust_change_n
    return (; condition,assumption,propeller_index,loads,residual=best.residual,
        periodic_converged=abs(periodicChange) <= tolerance,
        pitch_offset_deg=best.pitchOffset,motor_torque_nm=motorTorque,
        motor_power_w=motorTorque * loads.omega_radps,rotor=trimmedRotor)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    1 <= length(ARGS) <= 3 || error("Usage: run_trim.jl bohnisch|xu|chang [target_thrust_N] [speed_m/s]")
    constructors = (; bohnisch=() -> create_Bohnisch(; trim_condition=nothing,tractor=false),xu=xu_trim_case,chang=create_Chang)
    name = Symbol(ARGS[1])
    hasproperty(constructors,name) || error("Select bohnisch, xu, or chang")
    case = getproperty(constructors,name)()
    if length(ARGS) == 3
        operating_condition = merge(case.operating_condition,(; freestream_speed=parse(Float64,ARGS[3])))
        case = merge(case,(; operating_condition))
    end
    target_thrust_n = length(ARGS) >= 2 ? parse(Float64,ARGS[2]) : nothing
    if !isnothing(target_thrust_n)
        isfinite(target_thrust_n) && target_thrust_n > 0 ||
            throw(ArgumentError("target_thrust_N must be finite and positive"))
    end
    conditions = isnothing(target_thrust_n) ? (:windmilling,) : (:windmilling,:thrusting)
    for propeller_index in eachindex(case.propellers)
        for condition in conditions
            @printf("Trimming %s rotor %d in %s\n",name,propeller_index,condition)
            result = trim_propeller(case; propeller_index,condition,target_thrust_n)
            loads = result.loads
            @printf("  %s, RPM %.3f, J %.5f, pitch offset %+.4f deg\n",
                result.assumption,loads.rpm,loads.advance_ratio,result.pitch_offset_deg)
            if hasproperty(result.rotor,:beta75_deg)
                @printf("  Blade pitch at 75%% radius %.4f deg\n",result.rotor.beta75_deg)
            end
            @printf("  Thrust %+.3f N, aerodynamic moment %+.3f N m, motor power %+.3f W\n",
                loads.mean_thrust_n,loads.mean_torque_nm,result.motor_power_w)
            @printf("  Last-revolution changes: thrust %+.3f N, torque %+.3f N m\n",
                loads.periodic_thrust_change_n,loads.periodic_torque_change_nm)
            result.periodic_converged || println("  Last-revolution change exceeds the trim tolerance.")
        end
    end
end
