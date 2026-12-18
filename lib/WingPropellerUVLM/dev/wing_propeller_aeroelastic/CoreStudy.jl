# Finite-core study of the run_case.jl wing–propeller cases.
# Each study case is one run_case.jl configuration with the structure held
# undeformed (structural_load = :perturbation released after the end time), so
# only the aerodynamic discretization changes between cases. The wing and rotor
# loads of every accepted step are read from the UVLM system, with the same
# imperial nodal forces that load the structure.

module CoreStudy

using LinearAlgebra
using Printf
using DelimitedFiles
using WingPropellerUVLM
using WingPropellerUVLM: given_settings

const EXAMPLE_DIRECTORY = normpath(joinpath(@__DIR__,"..","..","examples","wing_propeller_aeroelastic"))
isdefined(Main,:WingPropellerAeroelastic) ||
    Base.include(Main,joinpath(EXAMPLE_DIRECTORY,"src","WingPropellerAeroelastic.jl"))
const WPA = Main.WingPropellerAeroelastic

export run_core_study,core_label,entry_label

"""Label of a core law: `r1.970mm` for a fixed radius, `seg0.010_chord0.030` for the factor law."""
core_label(core::Real) = @sprintf("r%.3fmm",1e3 * core)
core_label(core::NamedTuple) = @sprintf("seg%.3f_chord%.3f",core.segment,core.chord)

_core_settings(core::Real) = (; core_radius_m=Float64(core))
_core_settings(core::NamedTuple) = (; segment_core_factor=Float64(core.segment),chord_core_factor=Float64(core.chord))

"""Case parameters of one study case: the run_case.jl settings with the structure held."""
function core_study_parameters(study,entry,endTime)
    return WPA.override_settings(WPA.reference_parameters(study.caseName);
        wing=(; symmetric=study.wingSymmetry),
        simulation=(; freestream_speed_mps=study.freestreamSpeed,air_density_kgpm3=study.airDensity,
            angle_of_attack_deg=study.angleOfAttack,sideslip_deg=study.sideslip,
            azimuth_step_deg=entry.azimuthStep,end_time_s=endTime,interaction_on=study.interaction,
            structural_load=:perturbation),
        aerodynamic=_core_settings(entry.core),
        wake=(; wing_chords=study.wakeWingChords,propeller_revolutions=study.wakePropellerRevolutions),
        excitation=(; impulse_magnitude_nm=0.0,impulse_start_s=10 * endTime + 1,
            trim_average_revolutions=1.0))
end

function core_study_case(study,entry)
    meshKeywords = (; element_count=study.structuralElements,wing_spanwise_panels=study.wingSpanwisePanels,
        wing_chordwise_panels=entry.wingChordwisePanels,propeller_radial_panels=entry.propellerRadialPanels,
        propeller_chordwise_panels=entry.propellerChordwisePanels,propeller_attachment_eta=study.attachmentEta,
        operating_condition=study.operatingCondition,propeller_advance_ratio=study.advanceRatio)
    reference = core_study_parameters(study,entry,1.0)
    case = WPA.create_case(study.caseName,reference; given_settings(meshKeywords)...)
    case = WPA.case_at_airspeed(case,case.operating_condition.freestream_speed)
    angularSpeeds = [abs(WingPropellerUVLM.propeller_angular_speed(rotor,case.operating_condition))
                     for rotor in case.propellers]
    period = 2pi / maximum(angularSpeeds)
    endTime = study.simulatedRevolutions * period
    parameters = core_study_parameters(study,entry,endTime)
    case = WPA.create_case(study.caseName,parameters; given_settings(meshKeywords)...)
    problem = WPA.create_WingPropellerProblem(case,parameters)
    return problem,angularSpeeds,period,parameters
end

# Wing and rotor loads of the accepted step, in the UVLM axes (x aft, y span, z up)
function step_loads(uvlm)
    forces = imperial_nodal_forces(uvlm.system)
    positions = imperial_nodal_positions(uvlm.system)
    wingForce = sum(forces[1])
    wingRootMoment = sum(positions[1][i][2] * forces[1][i][3] for i in eachindex(forces[1]))
    rotors = map(uvlm.prop_surface_indices) do surfaces
        # Hub on the rotor axis: centroid of the load points of identical, evenly spaced blades
        hub = sum(sum(positions[s]) for s in surfaces) / sum(length(positions[s]) for s in surfaces)
        force = sum(sum(forces[s]) for s in surfaces)
        torque = sum(sum(cross(positions[s][i] - hub,forces[s][i])[1] for i in eachindex(forces[s]))
                     for s in surfaces)
        (; force,torque)
    end
    return (; wingForce,wingRootMoment,rotors)
end

"""Run one case; return its per-revolution means and periodicity."""
function run_case_entry(study,entry,io_history)
    problem,angularSpeeds,period,parameters = core_study_case(study,entry)
    uvlm = problem.uvlm
    rotorCount = length(uvlm.prop_surface_indices)
    history = Vector{Vector{Float64}}()
    commit = problem.aerodynamic.commit_step
    problem.aerodynamic = merge(problem.aerodynamic,(; commit_step=function (step,state,time,time_step)
        # The accepted trial's loads are in the system until the wake advances
        load = commit(step,state,time,time_step)
        loads = step_loads(uvlm)
        row = [time,loads.wingForce[1],loads.wingForce[3],loads.wingRootMoment]
        for rotor in loads.rotors
            append!(row,[rotor.force[1],rotor.force[2],rotor.force[3],rotor.torque])
        end
        push!(history,row)
        return load
    end))
    elapsed = @elapsed WPA.solve!(problem; verbose=false)
    data = reduce(hcat,history)'
    steps = size(data,1)
    stepsPerRevolution = round(Int,period / (problem.time[2] - problem.time[1]))
    revolutionMean(k) = vec(sum(data[steps-k*stepsPerRevolution+1:steps-(k-1)*stepsPerRevolution,2:end]; dims=1)) ./
                        stepsPerRevolution
    last = revolutionMean(1)
    previous = revolutionMean(2)
    averaged = sum(revolutionMean(k) for k = 1:study.averagedRevolutions) ./ study.averagedRevolutions
    change = abs.(last .- previous) ./ max.(abs.(last),1e-12)
    # Coefficients: CT = -Fx/(rho n^2 D^4), CQ = Q/(rho n^2 D^5)
    rho = parameters.simulation.air_density_kgpm3
    radius = parameters.propeller.radius_m
    coefficients = Float64[]
    for ip = 1:rotorCount
        n = angularSpeeds[ip] / 2pi
        thrust = -averaged[3+4(ip-1)+1]
        torque = averaged[3+4(ip-1)+4]
        append!(coefficients,[thrust / (rho * n^2 * (2radius)^4),torque / (rho * n^2 * (2radius)^5)])
    end
    if !isnothing(io_history)
        writedlm(io_history,data,',')
    end
    blade = parameters.propeller.chord_m
    shedLength = problem.case.operating_condition.freestream_speed * (problem.time[2] - problem.time[1])
    return (; averaged,change,coefficients,elapsed,stepsPerRevolution,shedLength,blade,rotorCount)
end

"""Summary column names for `rotorCount` rotors."""
function summary_header(rotorCount)
    header = ["label","core","wing_chordwise","prop_radial","prop_chordwise","azimuth_deg",
        "wing_Fx_N","wing_Fz_N","wing_root_moment_Nm"]
    for ip = 1:rotorCount
        append!(header,["rotor$(ip)_Fx_N","rotor$(ip)_Fy_N","rotor$(ip)_Fz_N","rotor$(ip)_torque_Nm"])
    end
    for ip = 1:rotorCount
        append!(header,["rotor$(ip)_CT","rotor$(ip)_CQ"])
    end
    append!(header,["max_rev_change","wing_Fz_rev_change","seconds"])
    return header
end

entry_label(entry) = string(core_label(entry.core),"_w",entry.wingChordwisePanels,"_pr",entry.propellerRadialPanels,
    "_pc",entry.propellerChordwisePanels,"_az",entry.azimuthStep)

"""
    run_core_study(study)

Run every entry of `study.cases` that is not yet in the summary CSV, appending
one summary row per case and saving each load history. Returns the summary file.
"""
function run_core_study(study)
    directory = study.outputDirectory
    mkpath(joinpath(directory,"histories"))
    summaryFile = joinpath(directory,"core_study_summary.csv")
    done = isfile(summaryFile) ? Set(String.(readdlm(summaryFile,','; header=true)[1][:,1])) : Set{String}()
    for entry in study.cases
        label = entry_label(entry)
        label in done && (println("skip $label (in summary)"); continue)
        println("run $label"); flush(stdout)
        historyFile = joinpath(directory,"histories",label * ".csv")
        result = open(historyFile,"w") do io
            run_case_entry(study,entry,io)
        end
        if !isfile(summaryFile)
            open(io -> writedlm(io,permutedims(summary_header(result.rotorCount)),','),summaryFile,"w")
        end
        row = Any[label,core_label(entry.core),entry.wingChordwisePanels,entry.propellerRadialPanels,
            entry.propellerChordwisePanels,entry.azimuthStep]
        append!(row,result.averaged)
        append!(row,result.coefficients)
        append!(row,[maximum(result.change),result.change[2],round(result.elapsed; digits=1)])
        open(io -> writedlm(io,permutedims(row),','),summaryFile,"a")
        @printf("  wing Fz = %.1f N, rotor 1 CT = %.5f, CQ = %.6f, max rev change = %.2e, %.0f s\n",
            result.averaged[2],result.coefficients[1],result.coefficients[2],maximum(result.change),result.elapsed)
        flush(stdout)
    end
    return summaryFile
end

end
