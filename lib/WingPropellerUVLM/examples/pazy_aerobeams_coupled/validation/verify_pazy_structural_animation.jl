const PAZY_EXAMPLE_DIR = normpath(joinpath(@__DIR__,".."))

# Render a short preview from a saved result, without rerunning the simulation.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/pazy_aerobeams_coupled/validation/verify_pazy_structural_animation.jl
using Serialization,Test
include(joinpath(PAZY_EXAMPLE_DIR,"PazyWingUVLMCoupling.jl"))
include(joinpath(PAZY_EXAMPLE_DIR,"PazyWingUVLMVisualization.jl"))

# Saved result (.jls) to render
resultFile = nothing # Set to a serialized Pazy result.

function verify_animation(result)
    # Work on a copy: preserve the stored solution and its full frame history.
    preview = deepcopy(result)
    problem = preview.structural_problem
    bcs = problem.model.BCs
    surface = problem.model.beams[1].attachments.surface
    elementAero = [e.aero for e in problem.model.assemblyData.elements]
    bcTypes = [copy(bc.definition.types) for bc in bcs]
    bcValues = [copy(bc.definition.values) for bc in bcs]
    renderEnv = (get(ENV,"MKL_THREADING_LAYER",nothing),get(ENV,"MKL_NUM_THREADS",nothing))
    # The investigation checkpoint kept only initial structural history. Append
    # its actual final solved state for this preview (no interpolation).
    if last(problem.solutionHistory.t) < last(preview.time)
        AeroBeams.save_time_step_data!(problem)
    end
    preview = merge(preview,(; animation_stride=max(1,length(problem.solutionHistory.t) - 1)))
    folder = joinpath(PAZY_EXAMPLE_DIR,"output","structural_style_preview")
    path = save_structural_animation(preview;
        output_path=joinpath(folder,"pazy_structure_preview.gif"),fps=1,
        camera=(45,45),surface_alpha=0.5,elastic_axis_linewidth=2.5,
        show_clamped_root=true,show_force_vectors=false,show_moment_vectors=false)
    Plots.savefig(joinpath(folder,"pazy_structure_preview.png"))
    @testset "Structural animation preserves the solution" begin
        @test isfile(path)
        @test problem.model.BCs === bcs
        @test problem.model.beams[1].attachments.surface === surface
        @test all(e.aero === original for (e,original) in zip(problem.model.assemblyData.elements,elementAero))
        @test [bc.definition.types for bc in bcs] == bcTypes
        @test [bc.definition.values for bc in bcs] == bcValues
        @test problem.systemArrays.x == result.structural_problem.systemArrays.x
        @test problem.solutionHistory.t[end] == last(result.time)
        @test (get(ENV,"MKL_THREADING_LAYER",nothing),get(ENV,"MKL_NUM_THREADS",nothing)) == renderEnv
    end
    println("Preview only (first/last stored states), not a new simulation: ",folder)
end

isnothing(resultFile) && error("Set resultFile to a serialized Pazy result (.jls)")
data = deserialize(resultFile)
Base.invokelatest(verify_animation,data)
