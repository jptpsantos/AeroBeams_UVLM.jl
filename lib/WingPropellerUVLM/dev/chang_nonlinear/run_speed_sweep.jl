# Independent mean-trim + pulse runs at several airspeeds (small-signal growth rates).
# Edit examples/nonlinear_wing_propeller/cases/chang_case.jl for the case; only the sweep controls are set here.

if !isdefined(@__MODULE__,:NonlinearWingPropeller)
    include(joinpath(@__DIR__,"..","..","examples","nonlinear_wing_propeller","src","NonlinearWingPropeller.jl"))
end
using .NonlinearWingPropeller

speeds = 50.0:10.0:90.0 # m/s
outputDirectory = joinpath(@__DIR__,"output","speed_sweep")

base = reference_parameters(:chang)
case = merge(base,(
    simulation=merge(base.simulation,(end_time_s=5.0,)),
    excitation=merge(base.excitation,(impulse_start_s=1.0,)),
    output=merge(base.output,(directory=outputDirectory,))))
speed_sweep = run_speed_sweep(case,speeds;
    fit_start_s=2.0,window_duration_s=0.2)
