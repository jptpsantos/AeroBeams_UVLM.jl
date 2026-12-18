# Nonlinear Xu and Bohnisch cases against the linear model of wing_propeller_aeroelastic
# (FORMULATION.md §14). Both models are built from one case definition:
#   1. wing-only natural frequencies: the linear Euler–Bernoulli beam and the
#      AeroBeams beam of build_wing;
#   2. the response to the same small nacelle pitch-moment pulse, unloaded start,
#      same blades, rotor speed, time step, wake length and finite core. The
#      linear model runs with the trapezoidal rule (newmark_alpha = 0) and
#      strong coupling, as the nonlinear driver.
# Small motions: the two responses should agree up to the beam discretizations.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/validation/compare_linear_model.jl
# Writes compare_<case>_linear_model.csv and .png to ../output.

using LinearAlgebra,DelimitedFiles
include(joinpath(@__DIR__,"..","src","NonlinearWingPropeller.jl"))
using .NonlinearWingPropeller
const CA = NonlinearWingPropeller
const WPA = CA.WPA
import WingPropellerUVLM as UVLM

# Cases and responses (nothing: the value of the case below)
cases = [:xu,:bohnisch]
modeCount = 6 # Wing-only frequencies compared.
duration = nothing # s; Xu 0.3, Bohnisch 0.15.
impulseMagnitude = nothing # N m; 500 (about 0.4 deg static mount rotation).
outputDirectory = joinpath(@__DIR__,"..","output")

const CASE_RESPONSE = (;
    xu=(; duration=0.3,impulse_start_s=0.01,impulse_duration_s=0.03,impulse_magnitude_nm=500.0),
    bohnisch=(; duration=0.15,impulse_start_s=0.005,impulse_duration_s=0.01,impulse_magnitude_nm=500.0))

"""Lowest `count` frequencies (Hz) of an AeroBeams model, from its eigenvalues."""
function aerobeams_frequencies(model,count)
    eigen = CA.AB.create_EigenProblem(model=deepcopy(model),systemSolver=CA.AB.create_LinearSolver(),
        eigenmethod=:fulldecomp)
    CA.AB.solve!(eigen)
    return sort(imag.(filter(λ -> imag(λ) > 2pi * 0.01,eigen.eigensolution.λ)))[1:count] ./ (2pi)
end

"""Root-mean-square difference of `b` from `a`, relative to the peak of `a`."""
relative_rms(a,b) = sqrt(sum(abs2,b .- a) / length(a)) / maximum(abs,a)

mkpath(outputDirectory)
for model in cases
    response = getproperty(CASE_RESPONSE,model)
    endTime = something(duration,response.duration)
    magnitude = something(impulseMagnitude,response.impulse_magnitude_nm)

    # Nonlinear problem (unloaded start)
    config = reference_parameters(model; initialization_mode=:unloaded)
    config = merge(config,(
        simulation=merge(config.simulation,(; end_time_s=endTime)),
        excitation=merge(config.excitation,(; impulse_start_s=response.impulse_start_s,
            impulse_duration_s=response.impulse_duration_s,impulse_magnitude_nm=magnitude)),
        output=merge(config.output,(; label="compare_$(model)",write_results=false,plot_results=false))))
    nonlinear = create_NonlinearWingPropellerProblem(config)
    reference = nonlinear.reference

    # 1. Wing-only natural frequencies
    linearWing = UVLM.assemble_wing_propeller_structure(reference.case.wing,[],
        reference.case.operating_condition)
    linearFrequencies = UVLM.structural_natural_frequencies(linearWing; count=modeCount)
    nonlinearFrequencies = aerobeams_frequencies(build_wing(reference).problem.model,modeCount)
    println("$model wing-only frequencies [Hz]")
    println("  linear:    ",round.(linearFrequencies; sigdigits=6))
    println("  AeroBeams: ",round.(nonlinearFrequencies; sigdigits=6))
    println("  difference [%]: ",round.(100 .* (nonlinearFrequencies ./ linearFrequencies .- 1); digits=3))

    # 2. Linear problem: the same case, pulse, core, wake and time step
    s = reference.settings
    settings = merge(s,(
        simulation=merge(s.simulation,(; structural_load=:total)),
        integration=merge(s.integration,(; time_integrator=:newmark_beta,newmark_alpha=0.0)),
        coupling=merge(s.coupling,(; scheme=:implicit_predictor_corrector,maximum_iterations=30,
            relaxation=config.solver.coupling_relaxation)),
        excitation=merge(s.excitation,(; impulse_propeller_indices=[1],impulse_magnitude_nm=magnitude,
            impulse_start_s=response.impulse_start_s,impulse_duration_s=response.impulse_duration_s))))
    linearCase = merge(reference.case,(; solver_options=WPA.solver_options_from(settings)))
    linear = WPA.create_WingPropellerProblem(linearCase,settings)
    t0 = time()
    WPA.solve!(linear)
    println("$model linear response: ",length(linear.time) - 1," steps, ",round(time() - t0; digits=1)," s")
    t0 = time()
    solve!(nonlinear)
    println("$model nonlinear response: ",length(nonlinear.time) - 1," steps, ",round(time() - t0; digits=1)," s")

    # Histories on the common time grid. Linear free DOFs per wing node (root
    # removed): u_span, u_chord, w_down, θ_span (nose up), θ_chord, θ_down;
    # then pitch and yaw of each mount.
    structural = linear.results.structural
    nodeCount = length(reference.case.wing.span_nodes)
    count = min(length(linear.time),length(nonlinear.time))
    maximum(abs.(linear.time[1:count] .- nonlinear.time[1:count])) <= 1e-9 ||
        error("The linear and nonlinear time grids differ")
    times = nonlinear.time[1:count]
    history(index) = [linear.results.displacement_history[k][index] for k = 1:count]
    linearPitch = history(structural.ndof_wing_free + 1)
    linearYaw = history(structural.ndof_wing_free + 2)
    linearTip = history(6 * (nodeCount - 2) + 3)
    linearTwist = history(6 * (nodeCount - 2) + 4)
    r = nonlinear.results
    tip = nonlinear.wing.wing_node_count
    nonlinearPitch = r[:rotor_angles][1,1:count]
    nonlinearYaw = r[:rotor_angles][2,1:count]
    # AeroBeams: z up and tip twist positive with the trailing edge up (nose down).
    nonlinearTip = -(r[:node_positions][3,tip,1:count] .- r[:node_positions][3,tip,1])
    nonlinearTwist = -r[:tip_twist_rad][1:count]

    println("$model response, peak linear / nonlinear and relative RMS difference:")
    for (name,a,b) in (("mount pitch [deg]",rad2deg.(linearPitch),rad2deg.(nonlinearPitch)),
        ("mount yaw [deg]",rad2deg.(linearYaw),rad2deg.(nonlinearYaw)),
        ("tip deflection, down [m]",linearTip,nonlinearTip),
        ("tip twist, nose up [deg]",rad2deg.(linearTwist),rad2deg.(nonlinearTwist)))
        println("  ",rpad(name,26),round(maximum(abs,a); sigdigits=4)," / ",round(maximum(abs,b); sigdigits=4),
            ", ",round(relative_rms(a,b); sigdigits=3))
    end

    prefix = joinpath(outputDirectory,"compare_$(model)_linear_model")
    open(prefix * ".csv","w") do io
        println(io,"time_s,linear_pitch_rad,nonlinear_pitch_rad,linear_yaw_rad,nonlinear_yaw_rad,",
            "linear_tip_down_m,nonlinear_tip_down_m,linear_tip_twist_rad,nonlinear_tip_twist_rad")
        writedlm(io,hcat(times,linearPitch,nonlinearPitch,linearYaw,nonlinearYaw,
            linearTip,nonlinearTip,linearTwist,nonlinearTwist),',')
    end
    P = CA.AB.Plots
    panels = [P.plot(times,[rad2deg.(a) rad2deg.(b)]; label=["linear" "AeroBeams"],ylabel)
              for (a,b,ylabel) in ((linearPitch,nonlinearPitch,"mount pitch [deg]"),
        (linearYaw,nonlinearYaw,"mount yaw [deg]"),(linearTwist,nonlinearTwist,"tip twist [deg]"))]
    push!(panels,P.plot(times,[linearTip nonlinearTip]; label=["linear" "AeroBeams"],
        ylabel="tip deflection, down [m]",xlabel="time [s]"))
    P.savefig(P.plot(panels...; layout=(4,1),size=(800,1000)),prefix * ".png")
    println("Written ",prefix,".csv and .png")
end
