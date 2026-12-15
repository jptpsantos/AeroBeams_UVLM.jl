# Pazy stepped-airspeed bifurcation: constant-speed plateaus swept up and/or
# down, with the response envelope of each plateau.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_stepped_bifurcation.jl
#
# Speeds in m/s, times in s.
if !isdefined(@__MODULE__,:PazySteppedBifurcation)
    include(joinpath(@__DIR__,"PazySteppedBifurcation.jl"))
end
using .PazySteppedBifurcation

# Speed schedule
U_min = 40.0
U_max = 50.0
dU = 1.0
plateau_time = 10.0
transient_time = 8.0 # Increase if convergence is unverified.
sweep_order = :up_down # Also :down_up, :upsweep or :downsweep.
angle_of_attack = deg2rad(5.0) # Root incidence.

# UVLM discretization
chordwise_panels = 10
spanwise_panels = 20
time_step_chords = 0.25
fixed_time_step = nothing
wake_length_chords = 5.0

# Pulse, on the first plateau only
pulse_amplitude = 0.1
pulse_start = 0.1
pulse_duration = 0.04

# Envelope extraction and checks
extrema_method = :quadratic # Derivative-zero peak refinement; or :sampled.
check_convergence = true
on_unconverged = :warn # :error saves then stops.

# Output
save_time_histories = false
save_boundary_states = false
plot_results = true
plot_options = (linewidth=2.8,markersize=3.4,formats=("png","pdf"))
dry_run = false # true: check the schedule only; no simulations, no output files.

configuration = (; U_min,U_max,dU,plateau_time,transient_time,sweep_order,angle_of_attack,
    chordwise_panels,spanwise_panels,time_step_chords,fixed_time_step,wake_length_chords,
    pulse_amplitude,pulse_start,pulse_duration,extrema_method,check_convergence,on_unconverged,
    save_time_histories,save_boundary_states,plot_results,plot_options)
if dry_run
    checked = run_pazy_stepped_bifurcation(; configuration...,dry_run=true)
    p = checked.plan
    println("Configuration accepted. $(length(p.plateaus)) plateaus, $(p.total_time) s total, dt=$(p.dt) s.")
    println("Speed order [m/s]: ",[x.airspeed_mps for x in p.plateaus])
    println("No simulations were run and no output files were created.")
else
    stepped_bifurcation_results = run_pazy_stepped_bifurcation(; configuration...)
    println("Stepped bifurcation outputs: ",stepped_bifurcation_results.output_directory)
end
