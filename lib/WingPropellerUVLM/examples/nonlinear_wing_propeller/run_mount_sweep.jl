# Mount stiffness of the Pazy nacelle: the isolated whirl-flutter speed of each stiffness,
# and the coupled response to the stiffness.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/run_mount_sweep.jl
#
# 1. Whirl-speed table (seconds, src/WhirlScreening.jl): for each rotor design and
#    operation and each pitch/yaw stiffness K of tableStiffnesses, the airspeed at which
#    the isolated nacelle (rigid nacelle on its springs, rigid wing, quasi-steady
#    Houbolt–Reed derivatives) becomes unstable, with the whirl frequency and direction
#    and the operating point there. Select a stiffness with pitchStiffness and
#    yawStiffness (run_case.jl) or the nacelle stiffnesses of cases/pazy_case.jl.
# 2. Coupled nonlinear response (about a day of CPU per point; coupledStudy = true):
#    AeroBeams wing + UVLM + rigid pylon at each stiffness of coupledStiffnesses (and the
#    locked nacelle) and airspeed, phase-matched pulse and baseline runs from the mean
#    equilibrium (run_speed_sweep): growth rate and frequency of the pulse response, and
#    the mean shaft torque of the installed rotor.
# Lengths in metres, time in seconds, frequencies in Hz, stiffness in N m/rad.

if !isdefined(@__MODULE__,:NonlinearWingPropeller)
    include(joinpath(@__DIR__,"src","NonlinearWingPropeller.jl"))
end
using .NonlinearWingPropeller
using WingPropellerUVLM: given_settings,override_settings
using DelimitedFiles,Printf,Plots

# Rotor and nacelle (nothing: cases/pazy_case.jl)
nacelleDrive = nothing # :components nacelle: :powered or :unpowered.
mountDamping = nothing # Mount damping ratio.

# 1. Whirl-speed table
tableRotors = [(:bohnisch_blade,:constant_rpm),(:bohnisch_blade,:constant_pitch),
    (:practical_blade,:constant_pitch),(:practical_blade,:constant_rpm)]
tableStiffnesses = [1.0,2.0,3.0,3.63,4.0,4.72,5.0,6.0,8.0,9.91,10.0,12.0,15.0] # N m/rad
checkSpeeds = 10.0:0.5:130.0 # m/s: airspeed grid (limited to the trim table at constant rpm).

# 2. Coupled nonlinear response
coupledStudy = false
propellerDesign = nothing # :bohnisch_blade or :practical_blade; nothing: the case value.
propellerOperation = nothing # nothing: the case value of the design.
coupledStiffnesses = [2.5,4.72,10.0] # N m/rad (pitch and yaw).
coupledLocked = true # Also the nacelle held rigidly on the wing.
coupledSpeeds = [70.0,80.0,90.0] # m/s
endTime = 1.5 # s after the mean equilibrium.
fitWindow = 0.1 # s, RMS windows of the growth fit.
wingWakeChords = nothing # Retained wing wake, chords.

outputDirectory = joinpath(@__DIR__,"output")

# Settings
configuration = override_settings(reference_parameters(:pazy);
    nacelle=(; drive=nacelleDrive,damping_ratio=mountDamping),
    wake=(; wing_chords=wingWakeChords))
withRotor(design,operation) = override_settings(configuration; propeller=(; design,operation))
mkpath(outputDirectory)

# 1. Whirl-speed table
println("1. Isolated whirl-flutter speed for each mount stiffness")
rows = Any[["design","operation","stiffness_nm_per_rad","mount_frequency_hz","damping_nms_per_rad",
    "whirl_speed_mps","whirl_frequency_hz","whirl_direction","rpm","beta75_deg"]]
for (design,operation) in tableRotors
    resolved = resolve_pazy_config(withRotor(design,operation))
    n,numerics = resolved.nacelle,pazy_rotor_numerics(resolved)
    lower,upper = pazy_speed_range(resolved)
    lower,upper = max(lower,first(checkSpeeds)),min(upper,last(checkSpeeds))
    println(@sprintf("  %s, %s: I_P = %.3e, I_x = %.3e kg m², ζ = %.3f; speeds %.1f-%.1f m/s",design,operation,
        n.pitch_yaw_inertia_kgm2,n.spin_inertia_kgm2,n.damping_ratio,lower,upper))
    for K in tableStiffnesses
        f = sqrt(K / n.pitch_yaw_inertia_kgm2) / 2pi
        C = 2n.damping_ratio * sqrt(K * n.pitch_yaw_inertia_kgm2)
        w = isolated_whirl_speed(resolved,f; speeds=checkSpeeds)
        if isfinite(w.speed) && w.direction != :none
            op = pazy_operating_point(resolved.propeller,numerics,w.speed)
            push!(rows,[design,operation,K,f,C,w.speed,w.frequency_hz,w.direction,op.Ω * 30 / pi,op.beta75_deg])
            println(@sprintf("    K = %6.2f N m/rad (%6.2f Hz, C = %.3e): whirl at %6.2f m/s, %5.2f Hz %s; %6.0f rpm, beta75 %.2f deg",
                K,f,C,w.speed,w.frequency_hz,w.direction,op.Ω * 30 / pi,op.beta75_deg))
        else
            # Stable over the grid (whirl above it) or unstable at its first speed (below it).
            bound = isfinite(w.speed) ? "below $(lower)" : "above $(upper)"
            push!(rows,[design,operation,K,f,C,bound,"","","",""])
            println(@sprintf("    K = %6.2f N m/rad (%6.2f Hz): whirl %s m/s",K,f,bound))
        end
    end
end
tableFile = joinpath(outputDirectory,"mount_whirl_speed_table.csv")
writedlm(tableFile,rows,',')
println("Wrote ",tableFile)

# 2. Coupled nonlinear response
if coupledStudy
    base = override_settings(configuration; propeller=(; design=propellerDesign,operation=propellerOperation))
    reference = resolve_pazy_config(base)
    design,operation = reference.propeller.design,reference.propeller.operation
    println("\n2. Coupled nonlinear response: ",design,", ",operation)
    mounts = Any[(; label="K $(K)",nacelle=(; pitch_stiffness_nm_per_rad=K,yaw_stiffness_nm_per_rad=K))
        for K in coupledStiffnesses]
    coupledLocked && push!(mounts,(; label="locked",nacelle=(; locked=true)))
    coupledRows = Any[["mount","speed_mps","coordinate","growth_rate_per_s","r_squared","frequency_hz","mean_CQ"]]
    for mount in mounts
        local config = override_settings(base; nacelle=mount.nacelle,
            simulation=(; end_time_s=endTime),
            solver=(; progress_frequency=2000),
            output=(; directory=outputDirectory,label="mount_sweep_$(design)_$(replace(mount.label," " => "_"))",
                write_results=true,plot_results=false))
        t0 = time()
        sweep = run_speed_sweep(config,coupledSpeeds; window_duration_s=fitWindow)
        for row in sweep.rows
            push!(coupledRows,[mount.label,row.speed_mps,row.coordinate,row.growth_rate_per_s,row.r_squared,
                row.frequency_hz,row.mean_CQ])
            println(@sprintf("  %s, V = %5.1f m/s, %s: growth %8.3f 1/s (R² %.2f), %.2f Hz, mean CQ %.2e",mount.label,
                row.speed_mps,row.coordinate,row.growth_rate_per_s,row.r_squared,row.frequency_hz,row.mean_CQ))
        end
        println(@sprintf("  %s done in %.0f s",mount.label,time() - t0))
        flush(stdout)
    end
    coupledFile = joinpath(outputDirectory,"mount_sweep_coupled_$(design)_$(operation).csv")
    writedlm(coupledFile,coupledRows,',')
    data = coupledRows[2:end]
    style = (; linewidth=3,markersize=5,legendfontsize=10,guidefontsize=13,tickfontsize=11,framestyle=:box)
    growthPlot = plot(; xlabel="Airspeed (m/s)",ylabel="Tip heave growth rate (1/s)",
        title="Coupled response, $(design), $(operation)",style...)
    for mount in mounts
        heave = [r for r in data if r[1] == mount.label && r[3] == "tip_heave"]
        plot!(growthPlot,getindex.(heave,2),getindex.(heave,4); marker=:circle,label=mount.label,style...)
    end
    hline!(growthPlot,[0.0]; color=:black,label="",linewidth=1)
    coupledFigure = replace(coupledFile,".csv" => ".png")
    savefig(plot(growthPlot; size=(800,550),margin=8Plots.mm),coupledFigure)
    println("Wrote ",coupledFile," and ",coupledFigure)
end
