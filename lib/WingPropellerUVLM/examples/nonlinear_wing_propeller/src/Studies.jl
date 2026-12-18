"""Fit a perturbation growth exponent from nonoverlapping RMS windows.

Use a *difference* between phase-matched perturbed and unperturbed trajectories.
A periodically forced rotor response on its own is not a flutter envelope.
The returned RÂ² and number of windows help identify an inadequate fit interval.
"""
function perturbation_growth_rate(time,signal; start_time,window_duration)
    length(time) == length(signal) || throw(DimensionMismatch("Signal/time lengths differ"))
    window_duration > 0 || throw(ArgumentError("Positive RMS window duration required"))
    centers,amplitudes = Float64[],Float64[]
    left = Float64(start_time)
    while left + window_duration <= last(time)
        indices = findall(t -> left <= t < left + window_duration,time)
        if length(indices) >= 3
            amplitude = sqrt(sum(abs2,signal[indices]) / length(indices))
            if isfinite(amplitude) && amplitude > 100eps(Float64)
                push!(centers,left + window_duration / 2)
                push!(amplitudes,amplitude)
            end
        end
        left += window_duration
    end
    length(centers) >= 4 || throw(ArgumentError("At least four resolved RMS windows required"))
    logamp = log.(amplitudes)
    A = hcat(ones(length(centers)),centers)
    fit = A \ logamp
    variance = sum(abs2,logamp .- sum(logamp) / length(logamp))
    r_squared = variance > 0 ? 1 - sum(abs2,logamp .- A * fit) / variance : NaN
    return (; growth_rate_per_s=fit[2],r_squared,window_centers=centers,rms_amplitudes=amplitudes)
end

"""Run phase-matched baseline/perturbed cases independently at each airspeed.

Each speed gets its own mean trim and developed wake. This is a small-signal
growth study, not branch continuation or a Floquet eigenanalysis. The complete
case results remain available for independent signal and convergence checks.
"""
function run_speed_sweep(config,speeds;
    fit_start_s=nothing,
    window_duration_s=0.1)
    config.initialization.mode == :mean_equilibrium || throw(ArgumentError(
        "Use independently converged mean equilibria for this speed sweep"))
    rows = NamedTuple[]
    runs = Any[]
    for speed in speeds
        speed > 0 || throw(ArgumentError("Positive airspeeds required"))
        localconfig = merge(config,(
            simulation=merge(config.simulation,(freestream_speed_mps=Float64(speed),)),
            output=merge(config.output,(write_results=false,plot_results=false))))
        baselineConfig = merge(localconfig,(excitation=merge(localconfig.excitation,
            (impulse_magnitude_nm=0.0,)),))
        baseline = solve!(create_NonlinearWingPropellerProblem(baselineConfig))
        perturbed = solve!(create_NonlinearWingPropellerProblem(localconfig))
        isapprox(baseline.phase_time_offset,perturbed.phase_time_offset; atol=1e-12,rtol=0) ||
            error("Baseline/perturbed initialization phases differ")
        perturbation = perturbed.results[:rotor_angles] .- baseline.results[:rotor_angles]
        # nothing: 0.2 s after the end of the pulse (resolved by the problem).
        pulse = perturbed.config.excitation
        start = something(fit_start_s,pulse.impulse_start_s + pulse.impulse_duration_s + 0.2)
        # Mean shaft torque of the unperturbed installed rotor over the fit interval, and
        # CQ = Q/(rho n^2 D^5): zero for a rotor that still windmills on the wing.
        p = baseline.reference.parameters
        steady = baseline.time .>= start
        torqueScale = p.ref.rho * (p.Ω / 2pi)^2 * (2p.R_prop)^5
        # Signals: the pitch and yaw of each mount (not for a locked nacelle, whose
        # angles stay zero) and the wing tip heave and twist (rotor 0).
        tip = perturbed.wing.wing_node_count
        signals = Any[]
        if !_locked_mount(perturbed)
            for rotor in eachindex(perturbed.rotors),coordinate = 1:2
                push!(signals,(rotor,coordinate == 1 ? "pitch" : "yaw",perturbation[2rotor-2+coordinate,:]))
            end
        end
        push!(signals,(0,"tip_heave",perturbed.results[:node_positions][3,tip,:] .- baseline.results[:node_positions][3,tip,:]))
        push!(signals,(0,"tip_twist",perturbed.results[:tip_twist_rad] .- baseline.results[:tip_twist_rad]))
        meanTorque = [sum(baseline.results[:shaft_torque_nm][rotor,steady]) / count(steady)
                      for rotor in eachindex(perturbed.rotors)]
        for (rotor,coordinate,signal) in signals
            fit = perturbation_growth_rate(perturbed.time,signal; start_time=start,window_duration=window_duration_s)
            # Wing rows carry the torque of the first rotor.
            torque = meanTorque[max(rotor,1)]
            push!(
                rows,
                (; speed_mps=Float64(speed),rotor,coordinate,
                    growth_rate_per_s=fit.growth_rate_per_s,r_squared=fit.r_squared,
                    frequency_hz=zero_crossing_frequency(perturbed.time,signal; start_time=start),
                    mean_torque_nm=torque,mean_CQ=torque / torqueScale)
            )
        end
        push!(runs,(; baseline,perturbed))
    end
    if config.output.write_results
        mkpath(config.output.directory)
        path = joinpath(config.output.directory,config.output.label * "_speed_sweep.csv")
        open(path,"w") do io
            println(io,"speed_mps,rotor,coordinate,growth_rate_per_s,r_squared,frequency_hz,mean_torque_nm,mean_CQ")
            for row in rows
                println(io,join(values(row),','))
            end
        end
    end
    return (; rows,runs)
end

"""Mean frequency (Hz) of a signal after `start_time` from its zero crossings (NaN if fewer than three)."""
function zero_crossing_frequency(time,signal; start_time)
    indices = findall(>=(start_time),time)
    crossings = Float64[]
    for k in indices[2:end]
        a,b = signal[k-1],signal[k]
        a * b < 0 && push!(crossings,time[k-1] + (time[k] - time[k-1]) * a / (a - b))
    end
    length(crossings) >= 3 || return NaN
    return (length(crossings) - 1) / (2 * (last(crossings) - first(crossings)))
end
