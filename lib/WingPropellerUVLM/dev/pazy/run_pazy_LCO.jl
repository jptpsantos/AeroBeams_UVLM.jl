# Pazy LCO: independent linear upsweep and downsweep, each initialized from its
# own coupled static equilibrium and developed wake.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_LCO.jl
#
# Speeds in m/s, durations in s. The earlier staircase sweep is run_pazy_LCO()
# of PazyLCOSweep.jl. Run plot_pazy_LCO.jl to replot strain versus speed from
# the saved branch CSVs.
include(joinpath(@__DIR__,"PazyLCOSweep.jl"))

# Ramps
initial_speed = 35.0
peak_speed = 52.0
upsweep_duration = 40.0
downsweep_duration = 20.0
angle_of_attack = deg2rad(5.0) # Root incidence.

lco_results = run_pazy_linear_LCO(;
    initial_speed,peak_speed,
    upsweep_duration,downsweep_duration,
    angle_of_attack)
