# Chang nonlinear case (AeroBeams beam + UVLM, chang_aerobeams_coupled), on a small mesh.
# Run from the repository root:
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/test/regression/chang_nonlinear.jl [--generate]

include(joinpath(@__DIR__,"regression_data.jl"))
include(joinpath(@__DIR__,"..","..","examples","chang_aerobeams_coupled","src","ChangAeroBeams.jl"))
using .ChangAeroBeams

# Same small configuration as validation/test_coupled_solver.jl, with a pitch impulse on the rotor
defaults = chang_aerobeams_defaults()
config = merge(defaults,(;
    wing=merge(defaults.wing,(; spanwise_panels=4,chordwise_panels=2)),
    propeller=merge(defaults.propeller,(; attachment_eta=[0.5],radial_panels=2,chordwise_panels=2)),
    simulation=merge(defaults.simulation,(; end_time_s=0.015,azimuth_step_deg=5.0,interaction_on=true)),
    wake=merge(defaults.wake,(; maximum_rows_wing=8,maximum_rows_propeller=8)),
    initialization=merge(defaults.initialization,(; mode=:unloaded)),
    excitation=merge(defaults.excitation,(; impulse_start_s=0.003,impulse_duration_s=0.005,impulse_magnitude_nm=200.0)),
    solver=merge(defaults.solver,(; support=:reduced,maximum_coupling_iterations=40,coupling_relaxation=0.7,progress_frequency=1000)),
    output=merge(defaults.output,(; write_results=false,plot_results=false))))

coupled = solve!(create_ChangAeroBeamsProblem(config))
coupled.completed || error("Chang nonlinear regression run did not complete")
# Node displacements from the initial positions (3 x nodes x steps, flattened), so small deflections are not hidden by the span
nodePositions = coupled.results[:node_positions]
check_regression_data("chang_nonlinear",(
    "time" => coupled.time,
    "eta" => coupled.results[:eta],
    "node_displacements" => nodePositions .- nodePositions[:,:,1:1]))
