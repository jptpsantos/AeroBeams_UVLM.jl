# V-g-f of the twin-propeller Chang eigenvalue model with the time-domain estimates
# written by eigen_vs_time_domain.jl: growth rate and frequency against airspeed, and
# the flutter speed and frequency of each propeller by each method.
#
# Run: julia +release lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/plot_eigen_vs_time_domain.jl

using DelimitedFiles, Plots, Printf

# ---- parameters ----
const RESULTS_DIRECTORY = joinpath(@__DIR__, "output", "eigen_vs_time_domain")
const RECORD_LENGTHS = (5.0, 10.0, 20.0)   # s, as in eigen_vs_time_domain.jl

const BLUE, ORANGE, GRAY = colorant"#257de0", colorant"#f47230", colorant"#8a8a8a"

data, header = readdlm(joinpath(RESULTS_DIRECTORY, "time_domain_damping.csv"), ','; header=true)
column(name) = Float64.(data[:, findfirst(==(name), vec(header))])
V, kicked, record = column("V"), column("kicked"), column("T")

"""Upward zero crossing of y(x) and the value of z there (linear interpolation)."""
function crossing(x, y, z)
    i = findfirst(j -> y[j] <= 0 < y[j+1], 1:length(y)-1)
    isnothing(i) && return (NaN, NaN)
    s = -y[i] / (y[i+1] - y[i])
    return (x[i] + s * (x[i+1] - x[i]), z[i] + s * (z[i+1] - z[i]))
end

rows(k, T) = findall((kicked .== k) .& (record .== T))
r0 = rows(1, first(RECORD_LENGTHS))
speeds = V[r0]
σin, σout, fin, fout = column("σin")[r0], column("σout")[r0], column("fin")[r0], column("fout")[r0]
eigenIn, eigenOut = crossing(speeds, σin, fin), crossing(speeds, σout, fout)

# Flutter speed and frequency per method: (inboard, outboard), each (V, f).
table = []
println("Flutter speed [m/s] and frequency [Hz] of each propeller")
@printf("  %-46s %17s %17s\n", "method", "inboard", "outboard")
show_row(name, a, b) = @printf("  %-46s %7.2f %5.2f Hz   %7.2f %5.2f Hz\n", name, a..., b...)
show_row("eigenvalues (V-g-f)", eigenIn, eigenOut)
push!(table, ("eigenvalues", "-", eigenIn, eigenOut))
for T in RECORD_LENGTHS
    p1, p2 = rows(1, T), rows(2, T)
    excited = (crossing(V[p1], column("mb1")[p1], column("f1")[p1]), crossing(V[p2], column("mb2")[p2], column("f2")[p2]))
    other = (crossing(V[p2], column("mb1")[p2], column("f1")[p2]), crossing(V[p1], column("mb2")[p1], column("f2")[p1]))
    era = (crossing(V[p2], column("era1")[p2], column("eraf1")[p2]), crossing(V[p2], column("era2")[p2], column("eraf2")[p2]))
    show_row(@sprintf("moving block, excited propeller, %.0f s", T), excited...)
    show_row(@sprintf("moving block, other propeller, %.0f s", T), other...)
    show_row(@sprintf("ERA, four pylon channels, %.0f s", T), era...)
    push!(table, ("moving block, excited propeller", T, excited...),
        ("moving block, other propeller", T, other...), ("ERA", T, era...))
end
@printf("  (moving-block frequency is the FFT bin: %.2f Hz spacing for %.0f s records)\n",
    column("resolution")[rows(2, first(RECORD_LENGTHS))[1]], first(RECORD_LENGTHS))
open(joinpath(RESULTS_DIRECTORY, "flutter_points.csv"), "w") do io
    println(io, "method,record_s,inboard_speed_mps,inboard_frequency_hz,outboard_speed_mps,outboard_frequency_hz")
    for (name, T, a, b) in table
        println(io, join((name, T, a..., b...), ","))
    end
end

default(fontfamily="Computer Modern", framestyle=:box, grid=false, legendfontsize=7, guidefontsize=10, titlefontsize=10)
panels = []
for (n, T) in enumerate(RECORD_LENGTHS)
    p1, p2 = rows(1, T), rows(2, T)
    g = plot(speeds, σin; color=BLUE, lw=2, label="eigenvalue, inboard-dominated", ylabel="σ [1/s]",
        title=@sprintf("%.0f s records", T), legend=(n == 1 ? :topleft : false))
    plot!(g, speeds, σout; color=ORANGE, lw=2, label="eigenvalue, outboard-dominated")
    hline!(g, [0.0]; color=GRAY, lw=0.8, label=false)
    scatter!(g, V[p1], column("mb1")[p1]; color=BLUE, ms=4, msw=0, label="moving block P1 pitch, kick on P1")
    scatter!(g, V[p2], column("mb2")[p2]; color=ORANGE, ms=4, msw=0, label="moving block P2 pitch, kick on P2")
    scatter!(g, V[p2], column("era1")[p2]; color=BLUE, marker=:xcross, ms=4, label="ERA, P1-dominated mode")
    scatter!(g, V[p2], column("era2")[p2]; color=ORANGE, marker=:xcross, ms=4, label="ERA, P2-dominated mode")
    scatter!(g, [eigenIn[1], eigenOut[1]], [0.0, 0.0]; color=:black, marker=:diamond, ms=5, label="eigenvalue flutter points")
    f = plot(speeds, fin; color=BLUE, lw=2, label=false, xlabel="Airspeed [m/s]", ylabel="Frequency [Hz]")
    plot!(f, speeds, fout; color=ORANGE, lw=2, label=false)
    scatter!(f, V[p1], column("f1")[p1]; color=BLUE, ms=4, msw=0, label=false)
    scatter!(f, V[p2], column("f2")[p2]; color=ORANGE, ms=4, msw=0, label=false)
    scatter!(f, V[p2], column("eraf1")[p2]; color=BLUE, marker=:xcross, ms=4, label=false)
    scatter!(f, V[p2], column("eraf2")[p2]; color=ORANGE, marker=:xcross, ms=4, label=false)
    scatter!(f, [eigenIn[1], eigenOut[1]], [eigenIn[2], eigenOut[2]]; color=:black, marker=:diamond, ms=5, label=false)
    vline!(g, [eigenIn[1], eigenOut[1]]; color=GRAY, ls=:dash, lw=0.8, label=false)
    vline!(f, [eigenIn[1], eigenOut[1]]; color=GRAY, ls=:dash, lw=0.8, label=false)
    push!(panels, (g, f))
end
savefig(plot([p[1] for p in panels]..., [p[2] for p in panels]...; layout=(2, length(panels)), size=(1300, 720),
    left_margin=5Plots.mm, bottom_margin=5Plots.mm), joinpath(RESULTS_DIRECTORY, "vgf_time_domain.png"))
println("figure and table in ", RESULTS_DIRECTORY)
