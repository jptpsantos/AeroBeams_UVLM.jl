# Result extraction and file-output helpers for the Chang example.

"""Create the configured output directory and return its paths."""
function chang_output_paths(output)
    mkpath(output.directory)
    return (; directory=output.directory,label=output.label)
end

"""
    write_chang_results(solution; wing, propeller, simulation, ...)

Save a complete run using its case configuration and visualization options.
The keyword-only method below handles CSV/summary extraction; this wrapper
forwards the solution diagnostics and optionally renders the accepted wake.
"""
function write_chang_results(solution;
    wing,propeller,simulation,time,time_steps,wing_node_count,dofs_per_node,
    density,visualization,output_directory,output_label
)
    results = write_chang_results(;
        time_integrator=solution.time_integrator,
        coupling_scheme=solution.coupling_scheme,
        displacement_history=solution.displacement_history,
        time,time_steps,
        last_step=solution.last_step,
        wing_node_count,
        degrees_of_freedom_per_node=dofs_per_node,
        number_of_propellers=length(propeller.attachment_eta),
        number_of_blades=isempty(propeller.attachment_eta) ? 0 : propeller.blades,
        propeller_eta=propeller.attachment_eta,
        span_length=wing.span_m,
        density,
        freestream_speed=simulation.freestream_speed_mps,
        interaction_on=simulation.interaction_on,
        near_field_force_model=simulation.near_field_force_model,
        propeller_moment_projection=simulation.propeller_moment_projection,
        requested_end_time=simulation.end_time_s,
        coupling_iterations=solution.coupling_iterations,
        coupling_state_residual=solution.coupling_state_residual,
        coupling_load_residual=solution.coupling_load_residual,
        coupling_equilibrium_residual=solution.coupling_equilibrium_residual,
        coupling_converged=solution.coupling_converged,
        output_directory,output_label,
        plot_results=visualization.plot_results,
        plot_time_limit=visualization.plot_time_limit_s
    )
    if visualization.animate_wake
        wake_animation_path = joinpath(output_directory,output_label * "_wing_wake.gif")
        animate_chang_wing_wake(
            solution.animation_surface_history,
            solution.animation_wake_history,
            solution.animation_active_wake_rows_history,
            solution.animation_time_history;
            output_path=wake_animation_path,
            fps=visualization.animation_fps,
            axis_limits=visualization.animation_axis_limits,
            tick_spacing=visualization.animation_tick_spacing_m
        )
        results = merge(results,(; wake_animation_path))
    end
    return results
end

function finite_maximum(values)
    finiteValues = filter(isfinite,collect(values))
    return isempty(finiteValues) ? NaN : maximum(finiteValues)
end

"""Write the Chang response history, validation summary, and optional plot."""
function write_chang_results(;
    time_integrator::Symbol,
    coupling_scheme::Symbol,
    displacement_history,
    time,
    time_steps,
    last_step::Integer,
    wing_node_count::Integer,
    degrees_of_freedom_per_node::Integer,
    number_of_propellers::Integer,
    number_of_blades::Integer,
    propeller_eta,
    span_length::Real,
    density::Real,
    freestream_speed::Real,
    interaction_on::Bool,
    near_field_force_model::Symbol,
    propeller_moment_projection::Symbol,
    requested_end_time::Real,
    coupling_iterations,
    coupling_state_residual,
    coupling_load_residual,
    coupling_equilibrium_residual,
    coupling_converged,
    output_directory::AbstractString,
    output_label::AbstractString,
    plot_results::Bool,
    plot_time_limit::Real
)
    println("Extracting validation results...")

    activeStepCount = min(last_step,length(time_steps))
    nStates = min(activeStepCount + 1,length(time))
    active_steps = 1:max(activeStepCount,1)
    time_history = collect(time[1:nStates])

    wingDOFs = (wing_node_count - 1) * degrees_of_freedom_per_node
    tipDisplacementIndex = wingDOFs - degrees_of_freedom_per_node + 3
    tipTwistIndex = wingDOFs - degrees_of_freedom_per_node + 4
    tip_displacement = [
        displacement_history[index][tipDisplacementIndex]
        for index = 1:nStates
    ]
    tip_twist = [
        displacement_history[index][tipTwistIndex]
        for index = 1:nStates
    ]
    propeller_pitch = [
        [
            displacement_history[index][wingDOFs+2*(propeller_index-1)+1]
            for index = 1:nStates
        ]
        for propeller_index = 1:number_of_propellers
    ]
    propeller_yaw = [
        [
            displacement_history[index][wingDOFs+2*(propeller_index-1)+2]
            for index = 1:nStates
        ]
        for propeller_index = 1:number_of_propellers
    ]

    propeller_attachment_node = [
        clamp(round(Int,propeller_eta[propeller_index] * (wing_node_count - 1)) + 1,1,wing_node_count)
        for propeller_index = 1:number_of_propellers
    ]
    propeller_attachment_twist = [
        [
            node == 1 ? zero(displacement_history[index][1]) :
            displacement_history[index][(node - 2) * degrees_of_freedom_per_node + 4]
            for index = 1:nStates
        ]
        for node in propeller_attachment_node
    ]

    history_path = joinpath(output_directory,output_label * "_history.csv")
    open(history_path,"w") do stream
        propellerHeaders = String[]
        for propeller_index = 1:number_of_propellers
            push!(propellerHeaders,"propeller_$(propeller_index)_pitch_deg")
            push!(propellerHeaders,"propeller_$(propeller_index)_yaw_deg")
            push!(propellerHeaders,"propeller_$(propeller_index)_attachment_node")
            push!(propellerHeaders,"propeller_$(propeller_index)_attachment_wing_twist_deg")
        end
        println(
            stream,
            join(
                [
                    "time_s",
                    "tip_displacement_m",
                    "tip_twist_deg",
                    propellerHeaders...,
                    "coupling_iterations",
                    "coupling_state_residual",
                    "coupling_load_residual",
                    "coupling_equilibrium_residual",
                    "coupling_converged"
                ],",")
        )

        for stateIndex = 1:nStates
            step_index = clamp(stateIndex - 1,1,max(activeStepCount,1))
            propellerValues = Float64[]
            for propeller_index = 1:number_of_propellers
                push!(propellerValues,rad2deg(propeller_pitch[propeller_index][stateIndex]))
                push!(propellerValues,rad2deg(propeller_yaw[propeller_index][stateIndex]))
                push!(propellerValues,propeller_attachment_node[propeller_index])
                push!(propellerValues,rad2deg(propeller_attachment_twist[propeller_index][stateIndex]))
            end
            values = Any[
                time_history[stateIndex],
                tip_displacement[stateIndex],
                rad2deg(tip_twist[stateIndex]),
                propellerValues...,
                stateIndex == 1 ? 0 : coupling_iterations[step_index],
                stateIndex == 1 ? 0.0 : coupling_state_residual[step_index],
                stateIndex == 1 ? 0.0 : coupling_load_residual[step_index],
                stateIndex == 1 ? 0.0 : coupling_equilibrium_residual[step_index],
                stateIndex == 1 ? true : coupling_converged[step_index]
            ]
            println(stream,join(values,","))
        end
    end

    history_is_finite = all(
        all(isfinite,displacement_history[index]) for index = 1:nStates
    )
    completed_all_steps = activeStepCount == length(time_steps)
    allStepsConverged = activeStepCount > 0 &&
                        all(coupling_converged[1:activeStepCount])
    validation_passed = history_is_finite && completed_all_steps && allStepsConverged

    summary_path = joinpath(output_directory,output_label * "_summary.txt")
    open(summary_path,"w") do stream
        println(stream,"Chang linear aeroelastic / UVLM validation")
        println(
            stream,
            "source_case = " * (number_of_propellers == 0 ?
             "run_chang_isolated_wing.jl" : "run_chang_linear_aeroelastic.jl")
        )
        println(stream,"isolated_wing = $(number_of_propellers == 0)")
        println(stream,"time_integrator = $time_integrator")
        println(stream,"coupling_scheme = $coupling_scheme")
        println(stream,"air_density_kg_m3 = $density")
        println(stream,"freestream_speed_m_s = $freestream_speed")
        println(stream,"number_of_propellers = $number_of_propellers")
        println(stream,"number_of_blades_per_propeller = $number_of_blades")
        println(stream,"interaction_on = $interaction_on")
        println(stream,"near_field_force_model = $near_field_force_model")
        println(stream,"propeller_moment_projection = $propeller_moment_projection")
        println(stream,"requested_end_time_s = $requested_end_time")
        println(stream,"integrated_end_time_s = $(time_history[end])")
        println(stream,"integrated_steps = $activeStepCount")
        println(stream,"completed_all_steps = $completed_all_steps")
        println(stream,"history_is_finite = $history_is_finite")
        println(stream,"all_coupling_steps_converged = $allStepsConverged")
        println(stream,"validation_passed = $validation_passed")
        println(stream,"max_coupling_iterations = $(maximum(coupling_iterations[active_steps]))")
        println(stream,"max_coupling_state_residual = $(finite_maximum(coupling_state_residual[active_steps]))")
        println(stream,"max_coupling_load_residual = $(finite_maximum(coupling_load_residual[active_steps]))")
        println(
            stream,
            "max_coupling_equilibrium_residual = $(finite_maximum(coupling_equilibrium_residual[active_steps]))"
        )
        println(stream,"max_abs_tip_displacement_m = $(maximum(abs,tip_displacement))")
        println(stream,"max_abs_tip_twist_deg = $(maximum(abs,rad2deg.(tip_twist)))")
        for propeller_index = 1:number_of_propellers
            println(
                stream,
                "propeller_$(propeller_index)_attachment_node = $(propeller_attachment_node[propeller_index])"
            )
            println(
                stream,
                "max_abs_propeller_$(propeller_index)_pitch_deg = $(maximum(abs,rad2deg.(propeller_pitch[propeller_index])))"
            )
            println(
                stream,
                "max_abs_propeller_$(propeller_index)_yaw_deg = $(maximum(abs,rad2deg.(propeller_yaw[propeller_index])))"
            )
        end
    end

    println("Validation history written to $history_path")
    println("Validation summary written to $summary_path")
    println("VALIDATION_PASSED=$validation_passed")

    plot_path = nothing
    if plot_results
        plot_path = joinpath(output_directory,output_label * "_history.png")
        plot_chang_time_histories(
            time_history,
            tip_displacement,
            tip_twist,
            propeller_pitch,
            propeller_yaw,
            propeller_eta;
            span_length,
            time_limit_s=plot_time_limit,
            output_path=plot_path
        )
    end

    return (;
        time_integrator,
        coupling_scheme,
        validation_passed,
        history_path,
        summary_path,
        plot_path,
        time=time_history,
        tip_displacement,
        tip_twist,
        propeller_pitch,
        propeller_yaw,
        propeller_attachment_node,
        propeller_attachment_twist
    )
end

"""Write organized histories; `df` is a NamedTuple of columns in CSV order."""
function export_chang_organized_history(chang_run; history_label=nothing)
    config = chang_run.config
    results = chang_run.results
    eta = config.propeller.attachment_eta
    attachment_nodes = results.propeller_attachment_node

    if length(eta) == 1
        df = (;
            time_s=results.time,
            tip_displacement_m=results.tip_displacement,
            tip_twist_deg=rad2deg.(results.tip_twist),
            propeller_1_pitch_deg=rad2deg.(results.propeller_pitch[1]),
            propeller_1_yaw_deg=rad2deg.(results.propeller_yaw[1]),
            propeller_1_attachment_node=fill(attachment_nodes[1],length(results.time)),
            propeller_1_attachment_wing_twist_deg=rad2deg.(results.propeller_attachment_twist[1])
        )
        csvName = "single_propeller_history.csv"
        txtName = "single_propeller_history.txt"
        header = "Chang single-propeller response history"
        printlnText = "time_s\tpropeller_1_pitch_deg\tpropeller_1_yaw_deg\tpropeller_1_attachment_node\tpropeller_1_attachment_wing_twist_deg\ttip_displacement_m\ttip_twist_deg"
    elseif length(eta) == 2
        perm = sortperm(eta)
        inboard_idx = perm[1]
        outboard_idx = perm[2]

        df = (;
            time_s=results.time,
            tip_displacement_m=results.tip_displacement,
            tip_twist_deg=rad2deg.(results.tip_twist),
            inboard_pitch_deg=rad2deg.(results.propeller_pitch[inboard_idx]),
            inboard_yaw_deg=rad2deg.(results.propeller_yaw[inboard_idx]),
            inboard_attachment_node=fill(attachment_nodes[inboard_idx],length(results.time)),
            inboard_attachment_wing_twist_deg=rad2deg.(results.propeller_attachment_twist[inboard_idx]),
            outboard_pitch_deg=rad2deg.(results.propeller_pitch[outboard_idx]),
            outboard_yaw_deg=rad2deg.(results.propeller_yaw[outboard_idx]),
            outboard_attachment_node=fill(attachment_nodes[outboard_idx],length(results.time)),
            outboard_attachment_wing_twist_deg=rad2deg.(results.propeller_attachment_twist[outboard_idx])
        )
        csvName = "multi_prop_A_C.csv"
        txtName = "multi_prop_A_C.txt"
        header = "Chang inboard/outboard response history"
        printlnText = "time_s\tinboard_pitch_deg\tinboard_yaw_deg\tinboard_attachment_node\tinboard_attachment_wing_twist_deg\toutboard_pitch_deg\toutboard_yaw_deg\toutboard_attachment_node\toutboard_attachment_wing_twist_deg\ttip_displacement_m\ttip_twist_deg"
    else
        error("This export helper supports 1 or 2 propellers. Got $(length(eta)).")
    end

    outputDir = joinpath(config.output.directory,"multi_prop")
    mkpath(outputDir)
    if !isnothing(history_label)
        csvName = history_label * ".csv"
        txtName = history_label * ".txt"
    end

    csv_path = joinpath(outputDir,csvName)
    open(csv_path,"w") do io
        println(io,join(keys(df),","))
        for i in eachindex(df.time_s)
            println(io,join(map(column -> column[i],values(df)),","))
        end
    end

    txt_path = joinpath(outputDir,txtName)
    open(txt_path,"w") do io
        println(io,header)
        if length(eta) == 2
            println(io,"inboard_propeller_index = $inboard_idx")
            println(io,"outboard_propeller_index = $outboard_idx")
            println(io,"inboard_attachment_node = $(attachment_nodes[inboard_idx])")
            println(io,"outboard_attachment_node = $(attachment_nodes[outboard_idx])")
            println(io,"eta_inboard = $(eta[inboard_idx])")
            println(io,"eta_outboard = $(eta[outboard_idx])")
        else
            println(io,"propeller_index = 1")
            println(io,"attachment_node = $(attachment_nodes[1])")
            println(io,"eta = $(eta[1])")
        end
        println(io,"")
        println(io,printlnText)
        for i in eachindex(df.time_s)
            if length(eta) == 2
                println(
                    io,
                    join(
                        [
                            df.time_s[i],
                            df.inboard_pitch_deg[i],
                            df.inboard_yaw_deg[i],
                            df.inboard_attachment_node[i],
                            df.inboard_attachment_wing_twist_deg[i],
                            df.outboard_pitch_deg[i],
                            df.outboard_yaw_deg[i],
                            df.outboard_attachment_node[i],
                            df.outboard_attachment_wing_twist_deg[i],
                            df.tip_displacement_m[i],
                            df.tip_twist_deg[i]
                        ],"\t")
                )
            else
                println(
                    io,
                    join(
                        [
                            df.time_s[i],
                            df.propeller_1_pitch_deg[i],
                            df.propeller_1_yaw_deg[i],
                            df.propeller_1_attachment_node[i],
                            df.propeller_1_attachment_wing_twist_deg[i],
                            df.tip_displacement_m[i],
                            df.tip_twist_deg[i]
                        ],"\t")
                )
            end
        end
    end

    println("Organized history CSV written to: $csv_path")
    println("Organized history text file written to: $txt_path")
    return (; csv_path,txt_path,df)
end
