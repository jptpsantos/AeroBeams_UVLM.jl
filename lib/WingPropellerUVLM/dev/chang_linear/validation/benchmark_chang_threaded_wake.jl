# Bounded synthetic-wake benchmark of the threaded wake commit. From the repository root:
# julia --threads=4 --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/validation/benchmark_chang_threaded_wake.jl
# Never launches a full simulation; asserts exact equality with the serial backend.
module ChangThreadedWakeBenchmark

using LinearAlgebra,StaticArrays,Printf,Statistics
import WingPropellerUVLM as W
include(joinpath(@__DIR__,"..","..","..","examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl"))
const C = ChangAeroelastic

function populate_wakes!(model,workspace)
    C.update_aero_geometry_for_state!(model,workspace,zeros(model.structural.ndof_free),0.0)
    p = model.parameters
    for isurf in eachindex(workspace.system.surfaces)
        panels = workspace.system.surfaces[isurf]
        for j in axes(workspace.system.wakes[isurf],2),i in axes(workspace.system.wakes[isurf],1)
            left,right = W.bottom_left(panels[end,j]),W.bottom_right(panels[end,j])
            function aged(point,age)
                translation = SVector(p.Vinf * age,0.0,0.0)
                isurf == 1 && return point + translation
                ip = div(isurf - 2,p.Nb_prop) + 1
                hub = workspace.T_hub_A_current[ip]
                return hub + W.RotationMatrix(p.Ω * age,1) * (point - hub) + translation
            end
            a,b = (i - 1) * p.dt[1],i * p.dt[1]
            workspace.system.wakes[isurf][i,j] = W.WakePanel(
                aged(left,a),aged(right,a),aged(left,b),aged(right,b),
                W.get_core_size(panels[end,j]),1.0 + 0.001i + 0.01j)
        end
    end
    for isurf in eachindex(workspace.system.surfaces)
        surface = workspace.system.surfaces[isurf]
        workspace.system.wake_shedding_locations[isurf] .=
            vcat([W.bottom_left(surface[end,j]) for j in axes(surface,2)],
                [W.bottom_right(surface[end,end])])
    end
    workspace.system.Γ .= 1.0
end

function measure_commit(f,input,workspace,dt,active_rows)
    system = deepcopy(input)
    stats = @timed f(system,system.freestream[],dt;
        repeated_points=workspace.repeated_points,nwake=active_rows,
        interaction_id=workspace.surface_interaction_id,
        interaction=false)
    return (; seconds=stats.time,system)
end

function benchmark_threaded_wake()
    BLAS.set_num_threads(1)
    config = C.load_chang_configuration()
    model = C.build_chang_model(config)
    workspace = C.build_chang_workspace(model)
    populate_wakes!(model,workspace)
    system,dt = workspace.system,model.parameters.dt[1]
    println("Bound panels: $(length(system.Γ)); wake panels: $(sum(length,system.wakes)); " *
        "Julia threads: $(Threads.nthreads())")
    for f in (W.advance_wake!,C.advance_threaded_wake!)  # compilation warmup
        measure_commit(f,system,workspace,dt,ones(Int,workspace.nsurf))
    end
    serial,threaded = Float64[],Float64[]
    for repetition = 1:3
        a = measure_commit(W.advance_wake!,system,workspace,dt,workspace.nwake)
        b = measure_commit(C.advance_threaded_wake!,system,workspace,dt,workspace.nwake)
        @assert a.system.V == b.system.V
        @assert a.system.wakes == b.system.wakes
        push!(serial,a.seconds)
        push!(threaded,b.seconds)
        @printf("Repetition %d: serial %.4f s, threaded %.4f s, speedup %.2fx; exact equality verified\n",
            repetition,a.seconds,b.seconds,a.seconds / b.seconds)
        flush(stdout)
    end
    @printf("Median wake-commit speedup: %.2fx\n",median(serial) / median(threaded))
end

benchmark_threaded_wake()
end # module
