# Damping identification of whirl responses from pylon pitch/yaw time histories.
#
# Two families, applied to the same histories:
#   per_channel_moving_block: the moving block of examples/MovingBlockDamping.jl on
#       one channel (one propeller's pitch or yaw), as a single-mode estimate;
#   era_modes: eigensystem realization of all pylon channels together, which
#       returns the eigenvalues (and mode shapes) of the linear response.
# validity checks the moving-block assumptions: one mode in the signal.
module WhirlIdentification

using LinearAlgebra,Statistics,DelimitedFiles
include(joinpath(@__DIR__,"..","..","examples","MovingBlockDamping.jl"))
using .MovingBlockDamping: moving_block_metrics

export read_history,per_channel_moving_block,moving_block_validity,era_modes,
    whirl_modes,zero_crossing

"""Read a run_case history CSV (comment lines and partial last lines skipped)."""
function read_history(file)
    lines = filter(l -> !startswith(l,"#"),readlines(file))
    columns = count(==(','),lines[1])
    lines = filter(l -> count(==(','),l) == columns && !endswith(l,","),lines)
    header = String.(split(lines[1],','))
    data = readdlm(IOBuffer(join(lines[2:end],'\n')),',',Float64)
    column(name) = data[:,findfirst(==(name),header)]
    pylon = hcat(column("propeller_1_pitch_deg"),column("propeller_1_yaw_deg"),
        (count(startswith("propeller_2"),header) > 0 ?
            (column("propeller_2_pitch_deg"),column("propeller_2_yaw_deg")) : ())...)
    return (time=column("time_s"),pylon)
end

"""Moving block on one signal over [window...], on a uniform time grid."""
function per_channel_moving_block(time,signal,window;kwargs...)
    rows = findall(t -> window[1] <= t <= window[2],time)
    step = (time[rows[end]] - time[rows[1]]) / (length(rows) - 1)
    uniformTime = time[rows[1]] .+ step .* (0:length(rows)-1)
    x = signal[rows] .- mean(signal[rows])
    return moving_block_metrics(uniformTime,x;kwargs...)
end

"""
    moving_block_validity(time, signal, window; shifts, block_durations)

Moving block of one signal, repeated with the window start shifted and with
other block lengths. A single damped mode gives the same λ in every case and a
straight log-amplitude line (R² near 1).
"""
function moving_block_validity(time,signal,window;shifts=(0.0,0.5,1.0),block_durations=(nothing,),kwargs...)
    results = []
    for shift in shifts, duration in block_durations
        w = (window[1]+shift,window[2])
        r = per_channel_moving_block(time,signal,w;block_duration_s=duration,kwargs...).summary
        push!(results,(shift,duration,λ=r.moving_block_lambda_per_s,f=r.frequency_hz,
            r2=r.fit_r_squared,block=r.block_size))
    end
    λs = [r.λ for r in results]
    return (cases=results,λ=first(λs),spread=maximum(λs)-minimum(λs),
        r2=minimum(r.r2 for r in results))
end

"""Average over one period (removes a rotor frequency and its harmonics)."""
function period_average(time,signals,period)
    isnothing(period) && return time,signals
    dt = time[2]-time[1]
    m = max(1,round(Int,period/dt))
    averaged = hcat([(c = cumsum(vcat(0.0,signals[:,j])); (c[m+1:end] .- c[1:end-m]) ./ m)
        for j in axes(signals,2)]...)
    return time[1:size(averaged,1)] .+ (m-1)*dt/2,averaged
end

"""
    era_modes(time, signals, window; order, rows, decimate, period, band)

Eigensystem realization of the multi-channel free response in `window`.
Returns the modes with frequency in `band`: frequency (Hz), growth rate σ (1/s)
and complex mode shape in the units of the signals.
"""
function era_modes(time,signals,window;order=12,rows=60,decimate=0.02,period=nothing,band=(2.5,6.0))
    t,Y0 = period_average(time,signals,period)
    idx = findall(x -> window[1] <= x <= window[2],t)
    s = max(1,round(Int,decimate/(t[2]-t[1])))
    idx = idx[1:s:end]
    Δ = t[idx[2]]-t[idx[1]]
    Y = Y0[idx,:]
    X = hcat(ones(length(idx)),t[idx] .- mean(t[idx]))
    Y = Y - X*(X\Y)
    scale = vec(std(Y;dims=1))
    Y = Y ./ scale'
    c = size(Y,1)-rows-1
    H(k) = reduce(vcat,[reduce(hcat,[Y[i+j+k,:] for j in 0:c-1]) for i in 1:rows])
    F = svd(H(0))
    U,S,V = F.U[:,1:order],F.S[1:order],F.V[:,1:order]
    Sm,Sh = Diagonal(1 ./ sqrt.(S)),Diagonal(sqrt.(S))
    E = eigen(Sm*U'*H(1)*V*Sm)
    Cm = (U*Sh)[1:size(Y,2),:]
    modes = []
    for (k,z) in enumerate(E.values)
        λ = log(complex(z))/Δ
        f = imag(λ)/2π
        band[1] < f < band[2] || continue
        push!(modes,(f=f,σ=real(λ),shape=(Cm*E.vectors[:,k]) .* scale))
    end
    return sort(modes;by=m -> m.f)
end

"""
Backward-whirl modes of a twin-propeller response from ERA, labelled by the
propeller with the larger pitch/yaw amplitude: (inboard=..., outboard=...).
"""
function whirl_modes(time,pylon,window;kwargs...)
    modes = era_modes(time,pylon,window;kwargs...)
    amplitude(m,i) = norm(m.shape[2i-1:2i])
    strong = sort(modes;by=m -> -(amplitude(m,1)+amplitude(m,2)))[1:min(2,end)]
    inboard = findfirst(m -> amplitude(m,1) >= amplitude(m,2),strong)
    outboard = findfirst(m -> amplitude(m,2) > amplitude(m,1),strong)
    pick(i) = isnothing(i) ? (f=NaN,σ=NaN,ratio=NaN) :
        (f=strong[i].f,σ=strong[i].σ,ratio=amplitude(strong[i],2)/amplitude(strong[i],1))
    return (inboard=pick(inboard),outboard=pick(outboard),all=modes)
end

"""Frequency from upward zero crossings, per pair of cycles: (time, Hz)."""
function zero_crossing(time,signal)
    x = signal .- mean(signal)
    up = [time[i] - x[i]*(time[i+1]-time[i])/(x[i+1]-x[i]) for i in 1:length(x)-1 if x[i] < 0 <= x[i+1]]
    return [((up[k]+up[k+2])/2,2/(up[k+2]-up[k])) for k in 1:2:length(up)-2]
end

end
