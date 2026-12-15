# Chang airspeed stability sweep.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_speed_sweep.jl

"""
Run consecutive Chang aeroelastic cases and stop at the first divergent case.

The default sweep is 80:1:84 m/s. Each case runs in a fresh Julia process and
writes its full console output to a per-speed log. A case is divergent when it
does not reach the requested end time, exceeds the hard propeller-angle limit,
or has a fitted pitch/yaw envelope growth rate and ratio above the configured
thresholds.
"""

using DelimitedFiles
using Printf
using Plots

const SWEEP_STUDY_DIR = @__DIR__
const SWEEP_EXAMPLE_DIR = normpath(joinpath(SWEEP_STUDY_DIR,".."))
const SWEEP_PACKAGE_DIR = normpath(joinpath(SWEEP_EXAMPLE_DIR,"..",".."))


# Sweep
firstSpeed = 80.0 # m/s
lastSpeed = 84.0 # m/s
speedStep = 1.0 # m/s
requestedEndTime = 3.0 # s
outputDirectory = joinpath(SWEEP_EXAMPLE_DIR,"output","speed_sweep_80_84")

# Divergence criteria
fitStart = 0.7 # s, start of the envelope fit
growthThreshold = 0.1 # 1/s
envelopeRatioThreshold = 1.05
minimumFitRSquared = 0.5
hardAngle = 15.0 # deg, propeller pitch/yaw limit that stops a case

# Case: changes to chang_case.jl applied to every speed
placement = nothing # nothing: the case-file placement
caseChanges = (;
    wing=(; spanwise_panels=30,chordwise_panels=5),
    propeller=(; radial_panels=10,chordwise_panels=10,rotation_rpm=1217.6962,trim_speed_mps=65.0),
    simulation=(; angle_of_attack_deg=0.0,azimuth_step_deg=2.5,interaction_on=false,
        near_field_force_model=:legacy_imperial_segments,
        propeller_moment_projection=:exact_virtual_work),
    aerodynamic=(; hub_load_arm_factor=0.5,segment_core_factor=0.025,chord_core_factor=0.01),
    wake=(; maximum_rows_wing=50,maximum_rows_propeller=72))

function speed_values(firstSpeed,lastSpeed,speed_step)
    speed_step > 0 || error("speedStep must be positive")
    lastSpeed >= firstSpeed || error(
        "lastSpeed must not be less than firstSpeed"
    )
    count = floor(Int,(lastSpeed - firstSpeed) / speed_step + 1.0e-10)
    values = [firstSpeed + index * speed_step for index = 0:count]
    if isempty(values) || values[end] < lastSpeed - 1.0e-10
        push!(values,lastSpeed)
    end
    return values
end

function local_absolute_peaks(time,signal; fit_start_s)
    indices = findall(value -> value >= fit_start_s,time)
    length(indices) >= 3 || return Float64[],Float64[]

    baseline = sum(signal[indices]) / length(indices)
    amplitude = abs.(signal .- baseline)
    peak_indices = Int[]
    for index = first(indices)+1:last(indices)-1
        if amplitude[index] > amplitude[index-1] &&
           amplitude[index] >= amplitude[index+1] &&
           amplitude[index] > 100 * eps(Float64)
            push!(peak_indices,index)
        end
    end
    return time[peak_indices],amplitude[peak_indices]
end

function oscillation_metrics(time,signal; fit_start_s,minimum_peaks=4)
    peakTime,peak_amplitude = local_absolute_peaks(time,signal; fit_start_s)
    if length(peakTime) < minimum_peaks
        return (;
            available=false,
            peak_count=length(peakTime),
            growth_rate_per_s=NaN,
            fitted_envelope_ratio=NaN,
            frequency_hz=NaN,
            fit_r_squared=NaN
        )
    end

    log_amplitude = log.(peak_amplitude)
    meanTime = sum(peakTime) / length(peakTime)
    meanLogAmplitude = sum(log_amplitude) / length(log_amplitude)
    centeredTime = peakTime .- meanTime
    denominator = sum(abs2,centeredTime)
    denominator > eps(Float64) || return (;
        available=false,
        peak_count=length(peakTime),
        growth_rate_per_s=NaN,
        fitted_envelope_ratio=NaN,
        frequency_hz=NaN,
        fit_r_squared=NaN
    )

    growth_rate = sum(centeredTime .* (log_amplitude .- meanLogAmplitude)) /
                  denominator
    fitted_log_amplitude = meanLogAmplitude .+ growth_rate .* centeredTime
    residualSumSquares = sum(abs2,log_amplitude .- fitted_log_amplitude)
    totalSumSquares = sum(abs2,log_amplitude .- meanLogAmplitude)
    fit_r_squared = totalSumSquares > eps(Float64) ?
                    1.0 - residualSumSquares / totalSumSquares : 1.0
    envelope_ratio = exp(growth_rate * (peakTime[end] - peakTime[1]))
    # Consecutive maxima of |signal| are normally half a cycle apart.
    meanHalfPeriod = sum(diff(peakTime)) / (length(peakTime) - 1)
    frequency_hz = 1.0 / (2.0 * meanHalfPeriod)

    return (;
        available=true,
        peak_count=length(peakTime),
        growth_rate_per_s=growth_rate,
        fitted_envelope_ratio=envelope_ratio,
        frequency_hz,
        fit_r_squared
    )
end

function read_response_history(history_path)
    raw,header_matrix = readdlm(history_path,',',header=true)
    headers = String.(vec(header_matrix))
    column(name) = begin
        index = findfirst(==(name),headers)
        isnothing(index) && error("Column '$name' is missing from $history_path")
        Float64.(raw[:,index])
    end
    return (;
        time=column("time_s"),
        tip_displacement=column("tip_displacement_m"),
        tip_twist=column("tip_twist_deg"),
        pitch=column("propeller_1_pitch_deg"),
        yaw=column("propeller_1_yaw_deg")
    )
end

function completed_requested_window(time,requested_end_time)
    isempty(time) && return false
    length(time) == 1 && return time[end] >= requested_end_time - eps(requested_end_time)
    finalStep = time[end] - time[end-1]
    return time[end] >= requested_end_time - 1.01 * finalStep
end

finite_or_blank(value) = isfinite(value) ? @sprintf("%.8g",value) : ""

function csv_field(value)
    text = string(value)
    if occursin(',',text) || occursin('"',text) || occursin('\n',text)
        return "\"" * replace(text,"\"" => "\"\"") * "\""
    end
    return text
end

function write_sweep_summary(path,results)
    headers = [
        "speed_mps",
        "status",
        "reason",
        "completed",
        "max_pitch_deg",
        "max_yaw_deg",
        "pitch_growth_rate_per_s",
        "yaw_growth_rate_per_s",
        "pitch_envelope_ratio",
        "yaw_envelope_ratio",
        "pitch_frequency_hz",
        "yaw_frequency_hz",
        "pitch_fit_r_squared",
        "yaw_fit_r_squared",
        "history_path",
        "log_path"
    ]
    open(path,"w") do stream
        println(stream,join(headers,','))
        for result in results
            values = [
                result.speed_mps,
                result.status,
                result.reason,
                result.completed,
                finite_or_blank(result.max_pitch_deg),
                finite_or_blank(result.max_yaw_deg),
                finite_or_blank(result.pitch.growth_rate_per_s),
                finite_or_blank(result.yaw.growth_rate_per_s),
                finite_or_blank(result.pitch.fitted_envelope_ratio),
                finite_or_blank(result.yaw.fitted_envelope_ratio),
                finite_or_blank(result.pitch.frequency_hz),
                finite_or_blank(result.yaw.frequency_hz),
                finite_or_blank(result.pitch.fit_r_squared),
                finite_or_blank(result.yaw.fit_r_squared),
                result.history_path,
                result.log_path
            ]
            println(stream,join(csv_field.(values),','))
        end
    end
    return path
end

"""Plot the wing and propeller histories from every completed speed case."""
function plot_sweep_time_histories(results,output_directory)
    availableResults = filter(result -> isfile(result.history_path),results)
    isempty(availableResults) && return nothing

    common_style = (
        linewidth=2.0,
        xlabel="Time (s)",
        framestyle=:box,
        gridalpha=0.25
    )
    tipDisplacementPlot = plot(
        ; ylabel="Tip displacement (mm)",title="Wing-tip displacement",
        common_style...
    )
    tipTwistPlot = plot(
        ; ylabel="Tip twist (deg)",title="Wing-tip twist",
        common_style...
    )
    pitchPlot = plot(
        ; ylabel="Pitch (deg)",title="Propeller pitch",
        common_style...
    )
    yawPlot = plot(
        ; ylabel="Yaw (deg)",title="Propeller yaw",
        common_style...
    )

    for (colorIndex,result) in enumerate(availableResults)
        response = read_response_history(result.history_path)
        label = @sprintf("%.0f m/s",result.speed_mps)
        plot!(
            tipDisplacementPlot,
            response.time,
            1.0e3 .* response.tip_displacement;
            color=colorIndex,
            label
        )
        plot!(
            tipTwistPlot,
            response.time,
            response.tip_twist;
            color=colorIndex,
            label
        )
        plot!(
            pitchPlot,
            response.time,
            response.pitch;
            color=colorIndex,
            label
        )
        plot!(
            yawPlot,
            response.time,
            response.yaw;
            color=colorIndex,
            label
        )
    end

    figure = plot(
        tipDisplacementPlot,
        tipTwistPlot,
        pitchPlot,
        yawPlot;
        layout=(2,2),
        size=(1400,900),
        plot_title="Chang speed-sweep time histories"
    )
    output_path = joinpath(output_directory,"speed_sweep_time_histories.png")
    savefig(figure,output_path)
    display(figure)
    println("[sweep] Time-history figure: $output_path")
    return output_path
end

function log_tail(path; line_count=30)
    isfile(path) || return String[]
    lines = readlines(path)
    return lines[max(1,length(lines) - line_count + 1):end]
end

function speed_token(speed)
    return replace(@sprintf("%.3f",speed),"-" => "m","." => "p")
end

"""Script run by the child Julia process of one speed."""
function case_script(speed,output_directory,output_label,endTime,hardAngle)
    module_path = joinpath(SWEEP_PACKAGE_DIR,"examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl")
    defaults = isnothing(placement) ? "chang_case_defaults()" :
               "chang_case_defaults(; placement=$(repr(placement)))"
    return """
    include($(repr(module_path)))
    using .ChangAeroelastic
    settings = override_settings($defaults; $(repr(caseChanges))...)
    settings = override_settings(settings;
        simulation=(; freestream_speed_mps=$(repr(speed)),end_time_s=$(repr(endTime))),
        integration=(; propeller_angle_limit_deg=$(repr(hardAngle))),
        output=(; plot_results=false,animate_wake=false,
            directory=$(repr(output_directory)),label=$(repr(output_label))))
    solve!(create_ChangProblem(load_chang_configuration(settings)))
    """
end

function run_speed_case(
    speed;
    output_directory,
    requested_end_time,
    fit_start_s,
    growth_threshold,
    envelope_ratio_threshold,
    minimum_fit_r_squared,
    hard_angle_deg
)
    token = speed_token(speed)
    output_label = "chang_speed_$(token)"
    history_path = joinpath(output_directory,output_label * "_history.csv")
    log_path = joinpath(output_directory,output_label * ".log")
    script = case_script(speed,output_directory,output_label,requested_end_time,hard_angle_deg)
    command = `$(Base.julia_cmd()) --project=$(SWEEP_PACKAGE_DIR) -e $script`

    println("\n[sweep] Running $(speed) m/s; full output -> $log_path")
    processSucceeded = open(log_path,"w") do stream
        process = run(
            pipeline(command,stdout=stream,stderr=stream);
            wait=false
        )
        wait(process)
        return success(process)
    end

    unavailable_metrics = (;
        available=false,
        peak_count=0,
        growth_rate_per_s=NaN,
        fitted_envelope_ratio=NaN,
        frequency_hz=NaN,
        fit_r_squared=NaN
    )
    if !processSucceeded || !isfile(history_path)
        reason = processSucceeded ? "history file was not produced" : "child process failed"
        return (;
            speed_mps=speed,
            status="failed",
            reason,
            completed=false,
            max_pitch_deg=NaN,
            max_yaw_deg=NaN,
            pitch=unavailable_metrics,
            yaw=unavailable_metrics,
            history_path,
            log_path
        )
    end

    response = read_response_history(history_path)
    all_finite = all(isfinite,response.time) && all(isfinite,response.pitch) &&
                 all(isfinite,response.yaw)
    # The production grid is 0:dT:Tend, so a completed run may end by less
    # than one dT before Tend when Tend is not an integer multiple of dT.
    completed = completed_requested_window(response.time,requested_end_time)
    maxPitch = isempty(response.pitch) ? NaN : maximum(abs,response.pitch)
    maxYaw = isempty(response.yaw) ? NaN : maximum(abs,response.yaw)
    pitch = oscillation_metrics(response.time,response.pitch; fit_start_s)
    yaw = oscillation_metrics(response.time,response.yaw; fit_start_s)

    hardDivergence = !all_finite || !completed ||
                     max(maxPitch,maxYaw) >= hard_angle_deg
    pitchGrowth =
        pitch.available &&
        pitch.growth_rate_per_s >= growth_threshold &&
        pitch.fitted_envelope_ratio >= envelope_ratio_threshold &&
        pitch.fit_r_squared >= minimum_fit_r_squared
    yawGrowth =
        yaw.available &&
        yaw.growth_rate_per_s >= growth_threshold &&
        yaw.fitted_envelope_ratio >= envelope_ratio_threshold &&
        yaw.fit_r_squared >= minimum_fit_r_squared

    if hardDivergence
        status = "divergent"
        reason =
            !all_finite ? "non-finite response" :
            !completed ? "simulation stopped before requested end time" :
            "hard propeller-angle limit reached"
    elseif pitchGrowth || yawGrowth
        status = "divergent"
        growingChannels = join(
            [name for (name,growing) in (("pitch",pitchGrowth),("yaw",yawGrowth)) if growing],
            " and "
        )
        reason = "$growingChannels envelope is growing"
    elseif !pitch.available && !yaw.available
        status = "indeterminate"
        reason = "too few post-impulse peaks for a growth fit"
    else
        status = "stable"
        reason = "no channel met the divergence thresholds"
    end

    return (;
        speed_mps=speed,
        status,
        reason,
        completed,
        max_pitch_deg=maxPitch,
        max_yaw_deg=maxYaw,
        pitch,
        yaw,
        history_path,
        log_path
    )
end

function print_case_result(result)
    println(
        @sprintf(
            "[sweep] %6.2f m/s  %-13s max |pitch/yaw| = %8.4f / %8.4f deg",
            result.speed_mps,
            uppercase(result.status),
            result.max_pitch_deg,
            result.max_yaw_deg,
        )
    )
    for (name,metrics) in (("pitch",result.pitch),("yaw",result.yaw))
        if metrics.available
            println(
                @sprintf(
                    "        %-5s sigma=%+.5f /s, ratio=%.4f, f=%.4f Hz, R2=%.3f, peaks=%d",
                    name,
                    metrics.growth_rate_per_s,
                    metrics.fitted_envelope_ratio,
                    metrics.frequency_hz,
                    metrics.fit_r_squared,
                    metrics.peak_count,
                )
            )
        else
            println("        $name: insufficient peaks ($(metrics.peak_count))")
        end
    end
    println("        reason: $(result.reason)")
end

function run_chang_speed_sweep()
    speed_step = speedStep
    requested_end_time = requestedEndTime
    fit_start_s = fitStart
    growth_threshold = growthThreshold
    envelope_ratio_threshold = envelopeRatioThreshold
    minimum_fit_r_squared = minimumFitRSquared
    hard_angle_deg = hardAngle
    output_directory = abspath(outputDirectory)

    requested_end_time > fit_start_s || error("requestedEndTime must be greater than fitStart")
    envelope_ratio_threshold > 1 || error("envelopeRatioThreshold must exceed 1")
    0 <= minimum_fit_r_squared <= 1 || error("minimumFitRSquared must be in [0, 1]")
    hard_angle_deg > 0 || error("hardAngle must be positive")
    mkpath(output_directory)
    summary_path = joinpath(output_directory,"speed_sweep_summary.csv")
    speeds = speed_values(firstSpeed,lastSpeed,speed_step)

    println("Chang speed sweep: $(first(speeds)):$(speed_step):$(last(speeds)) m/s")
    println(
        "Divergence: sigma >= $growth_threshold /s, fitted ratio >= " *
        "$envelope_ratio_threshold, R2 >= $minimum_fit_r_squared, or " *
        "|propeller angle| >= $hard_angle_deg deg"
    )
    println("Results directory: $output_directory")

    results = NamedTuple[]
    for speed in speeds
        result = run_speed_case(
            speed;
            output_directory,
            requested_end_time,
            fit_start_s,
            growth_threshold,
            envelope_ratio_threshold,
            minimum_fit_r_squared,
            hard_angle_deg
        )
        push!(results,result)
        write_sweep_summary(summary_path,results)
        print_case_result(result)

        if result.status in ("divergent","failed")
            println("\n[sweep] STOPPED at $(result.speed_mps) m/s ($(result.status)).")
            println("[sweep] Last lines of the case output:")
            foreach(line -> println("  " * line),log_tail(result.log_path))
            break
        end
    end

    println("\n[sweep] Summary: $summary_path")
    plot_sweep_time_histories(results,output_directory)
    return results
end

speed_sweep_results = run_chang_speed_sweep()
