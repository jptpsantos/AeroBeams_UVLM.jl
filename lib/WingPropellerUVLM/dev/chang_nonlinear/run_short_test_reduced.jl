# Short nonlinear test: reduced (Chang) pylon, single propeller at 83% span, 0.3 s.
# Flow condition and pulse follow the linear single-propeller case (chang_case.jl).

const NL_DIR = @__DIR__
include(joinpath(NL_DIR,"..","..","examples","nonlinear_wing_propeller","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller

base = reference_parameters(:chang)
outputDirectory = joinpath(NL_DIR,"output","short_test_reduced_eta083")
config = merge(base,(
    propeller=merge(base.propeller,(attachment_eta=[0.83],)),
    simulation=merge(base.simulation,(freestream_speed_mps=82.0,end_time_s=0.3,interaction_on=false)),
    excitation=merge(base.excitation,(impulse_start_s=0.1,impulse_duration_s=0.15,
        impulse_magnitude_nm=1000.0,impulse_rotor=1)),
    solver=merge(base.solver,(support=:reduced,speed_policy=:fixed_advance_ratio,progress_frequency=20)),
    output=merge(base.output,(directory=outputDirectory,label="chang_aerobeams_reduced_eta083_82mps",
        plot_results=false))))
@time coupled = solve!(create_NonlinearWingPropellerProblem(config))
println("history: ",coupled.results[:paths].history)
