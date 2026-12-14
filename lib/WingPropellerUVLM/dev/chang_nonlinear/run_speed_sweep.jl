# Independent mean-trim + pulse runs at several airspeeds (small-signal growth rates).
# Edit chang_aerobeams_case.jl for the case; only the sweep controls are set here.

if !isdefined(@__MODULE__,:ChangAeroBeams)
    include(joinpath(@__DIR__,"..","..","examples","chang_aerobeams_coupled","src","ChangAeroBeams.jl"))
end
using .ChangAeroBeams

speeds = 50.0:10.0:90.0 # m/s
outputDirectory = joinpath(@__DIR__,"output","speed_sweep")

base = chang_aerobeams_defaults()
case = merge(base,(
    simulation=merge(base.simulation,(end_time_s=5.0,)),
    excitation=merge(base.excitation,(impulse_start_s=1.0,)),
    output=merge(base.output,(directory=outputDirectory,))))
speed_sweep = run_chang_aerobeams_speed_sweep(case,speeds;
    fit_start_s=2.0,window_duration_s=0.2)
