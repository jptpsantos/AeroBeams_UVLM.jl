using Test,LinearAlgebra
include(joinpath(@__DIR__,"..","PazyWingUVLMCoupling.jl"))
BLAS.set_num_threads(1)

function swept_structural_step(; force=1e-20,absTol=1e-8,relTol=1e-12)
    pazy = create_pazy_uvlm_structure(mesh=:refined,sweepAngle=deg2rad(10.0),
        beamWingtipRod=true,nElementsWingtipRod=12,tipMassConfig=:LE)
    dt = 0.25 * pazy.chord / 45.0
    solver = AeroBeams.create_NewtonRaphson(maxIter=20,absTol=absTol,relTol=relTol)
    problem = AeroBeams.create_DynamicProblem(model=pazy.model,
        timeVector=[0.0,dt],systemSolver=solver)
    AeroBeamsCoupling.prepare_structural_problem!(problem)
    AeroBeams.update_time_state!(problem,2)
    AeroBeams.update_equivalent_states_rates!(problem)
    loads = zeros(6,pazy.n_elements+1)
    loads[1,end] = force
    apply_pazy_nodal_loads!(problem,loads,dt)
    return problem
end

@testset "Swept Pazy Newton roundoff" begin
    @testset "Roundoff convergence uses full loads" begin
        problem = swept_structural_step()
        native = deepcopy(problem)
        AeroBeams.solve_time_step!(native)
        @test !native.systemSolver.loadStepState.convergedFinalSolution
        @test norm(native.systemArrays.residual,Inf) < eps(Float64)
        @test norm(native.systemArrays.Δx) < eps(Float64)
        # A previous partial load factor must never certify the next full step.
        problem.systemSolver.loadStepState.σ = 0.5
        solve_pazy_time_step!(problem)
        solver = problem.systemSolver
        @test solver.loadStepState.convergedFinalSolution
        @test solver.loadStepState.σ == 1.0
        @test norm(problem.systemArrays.Δx) < eps(Float64)
        AeroBeams.f!(problem)
        @test norm(problem.systemArrays.residual,Inf) < eps(Float64)
        @test norm(problem.systemArrays.x) > 0
        @test solver.props.relTol == 1e-12
    end

    @testset "Finite loads retain native Newton convergence" begin
        problem = swept_structural_step(force=0.01,absTol=1e-10,relTol=1e-8)
        native = deepcopy(problem)
        AeroBeams.solve_time_step!(native)
        solve_pazy_time_step!(problem)
        @test native.systemSolver.loadStepState.convergedFinalSolution
        @test problem.systemSolver.loadStepState.convergedFinalSolution
        @test problem.systemArrays.x ≈ native.systemArrays.x rtol=1e-12 atol=1e-16
        @test problem.systemSolver.state.ϵ_rel < problem.systemSolver.props.relTol
        @test norm(problem.systemArrays.Δx) > eps(Float64)
        # Exercise a subsequent solve starting with a finite response as well.
        AeroBeams.solve_time_step!(native)
        solve_pazy_time_step!(problem)
        @test problem.systemArrays.x ≈ native.systemArrays.x rtol=1e-12 atol=1e-16
    end

    @testset "Absolute tolerance is still required" begin
        problem = swept_structural_step(absTol=1e-40)
        native = deepcopy(problem)
        AeroBeams.solve_time_step!(native)
        solve_pazy_time_step!(problem)
        @test !native.systemSolver.loadStepState.convergedFinalSolution
        @test !problem.systemSolver.loadStepState.convergedFinalSolution
        @test problem.systemArrays.x ≈ native.systemArrays.x rtol=1e-12 atol=1e-40
    end
end
