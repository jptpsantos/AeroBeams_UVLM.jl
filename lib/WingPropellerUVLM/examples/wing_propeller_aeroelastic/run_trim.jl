# Isolated rigid-rotor shaft trim of one wing-propeller case: windmilling, and
# thrusting when a target thrust is given.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/wing_propeller_aeroelastic/run_trim.jl
include(joinpath(@__DIR__,"src","shaft_trim.jl"))

# Case and targets
caseName = :xu # :bohnisch, :xu or :chang
targetThrust = nothing # N per rotor; nothing trims windmilling only.
freestreamSpeed = nothing # m/s; nothing keeps the case value.

constructors = (; bohnisch=() -> create_Bohnisch(; trim_condition=nothing,tractor=false),xu=xu_trim_case,chang=create_Chang)
hasproperty(constructors,caseName) || error("Select :bohnisch, :xu or :chang")
case = getproperty(constructors,caseName)()
if !isnothing(freestreamSpeed)
    operating_condition = merge(case.operating_condition,(; freestream_speed=Float64(freestreamSpeed)))
    case = merge(case,(; operating_condition))
end
target_thrust_n = isnothing(targetThrust) ? nothing : Float64(targetThrust)
if !isnothing(target_thrust_n)
    isfinite(target_thrust_n) && target_thrust_n > 0 ||
        throw(ArgumentError("targetThrust must be finite and positive"))
end
conditions = isnothing(target_thrust_n) ? (:windmilling,) : (:windmilling,:thrusting)
for propeller_index in eachindex(case.propellers)
    for condition in conditions
        @printf("Trimming %s rotor %d in %s\n",caseName,propeller_index,condition)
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
