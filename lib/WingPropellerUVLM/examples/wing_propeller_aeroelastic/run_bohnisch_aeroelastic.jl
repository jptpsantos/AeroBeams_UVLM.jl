# Edit bohnisch_case_defaults() in cases/bohnisch_case.jl, then run this file.
include(joinpath(@__DIR__,"run_case.jl"))

run_bohnisch_example(config=bohnisch_case_defaults()) = run_wing_propeller_case(config)

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    bohnisch_run = run_bohnisch_example()
    results = bohnisch_run.results
end
