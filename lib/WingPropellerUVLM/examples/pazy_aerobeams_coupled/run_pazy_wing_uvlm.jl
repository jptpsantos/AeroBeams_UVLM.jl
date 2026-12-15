# This file can be run directly from the IDE or from either local Julia project.
include(joinpath(@__DIR__,"PazyWingUVLMCoupling.jl"))
include(joinpath(@__DIR__,"PazyWingUVLMVisualization.jl"))
include(joinpath(@__DIR__,"..","MovingBlockDamping.jl"))

# Native AeroBeams Pazy options (same keyword names as create_Pazy).
mesh = :refined                      # :nominal or :refined structural mesh
sweepAngle = deg2rad(10.0)             # available data: 0, 10 or 20 degrees
useAePW3Matrices = false               # original AePW3 data: straight, nominal only
withWingtipRod = true                 # false: straight wing without the rod
beamWingtipRod = false                # explicit flexible rod: 0, 10 or 20 degrees
nElementsWingtipRod = 16              # explicit rod mesh (at least 4 elements)
tipMassConfig = :TE        # swept wing: :baseline, :LE or :TE
tipRodInertiaCorrection = true # lumped rod correction; disable for beam rod

# Flight conditions
airspeed = 73                     # m/s
density = 1.225                       # kg/m^3
angle_of_attack = deg2rad(6.0)
sideslip = deg2rad(0.0)               # use symmetric_wing=false for nonzero sideslip

# Smooth startup: ramp from 5% to 100% airspeed, then hold before the tip pulse.
initial_airspeed_fraction = 1.0
airspeed_ramp_duration = 0.0           # seconds; must not exceed settling_time

# UVLM mesh (independent of the selected AeroBeams structural mesh)
chordwise_panels = 10
spanwise_panels = 20
symmetric_wing = true                 # mirror wing and wake across UVLM y=0
# false: isolated cantilever, without its image

# Physical timestep: dt = time_step_chords * chord / airspeed.
# Matching gives the nominal wake-row length U*dt = chord/chordwise_panels.
# Otherwise keep the current mesh-independent 0.25-chord timestep.
match_wake_panel_chord = false
time_step_chords = 0.25
if match_wake_panel_chord
    time_step_chords = 1 / chordwise_panels
end

# Retained wake length. One row is shed per timestep; old rows are discarded.
# Since U*dt = time_step_chords*chord, N rows retain approximately
# N*time_step_chords chord lengths at the target airspeed.
wake_length_chords = 5.0             # nominal retained length / wing chord
@assert isfinite(wake_length_chords) && wake_length_chords > 0
maximum_wake_rows = ceil(Int,wake_length_chords / time_step_chords)
# To specify the row count directly, replace the expression above with e.g. 80.
# The wake starts empty and grows to this limit. Induced velocities deform it.

# UVLM solver controls
core_radius = 1e-6                    # vortex core radius [m], strictly positive
wake_shedding_fraction = 0.1          # trailing-edge offset = fraction * V_relative * dt
# allowed range: 0 to 1; this does not set wake length
aerodynamic_interaction = true       # influence between different surface groups
# no effect with this single wing; NOT a roll-up switch

# Store UVLM circulation and total force/moment histories in result.
save_uvlm_history = true
uvlm_save_frequency = 1               # save every N accepted steps (final step always saved)

# AeroBeams structural time integration
structural_integration = :newmark     # :newmark, :bdf2, or :gen_alpha
generalized_alpha_rho_inf = 0.9       # used only for :gen_alpha

# AeroBeams Newton-Raphson controls
newton_maximum_iterations = 100
newton_absolute_tolerance = 1e-4
newton_relative_tolerance = 1e-4
newton_display_iterations = true       # print i, load factor and convergence errors
newton_always_update_jacobian = true

# Coupling scheme: :strong iterates geometry and loads to convergence;
# :loose performs one explicit UVLM -> AeroBeams pass per physical timestep.
coupling_scheme = :strong           # choose :strong or :loose
# UVLM surface velocity: :finite_difference differences the grids;
# :analytic uses the beam nodal rates, x_dot = u_dot + omega x offset.
surface_velocity = :finite_difference
coupling_maximum_iterations = 300        # used only by :strong
coupling_relaxation = 0.5              # :strong geometry relaxation
coupling_geometry_tolerance = 1e-4     # max interface-coordinate change / chord
coupling_load_tolerance = 1e-4         # relative nodal force/moment change
coupling_display_iterations = false    # true: print every inner FSI iteration

duration = 1.0                        # total simulated time, approximately [s]
settling_time = 0.2                   # time at which the tip pulse starts [s]
perturbation_amplitude = 0.0         # tip-force multiplier [N]
perturbation_duration = 0.1          # pulse duration [s]
progress_frequency = 1                # 1: print every step; 100: every 100 steps

# Animation output (independent of UVLM force-history storage)
generate_animations = false
generate_time_history_plot = true
analyze_tip_twist = true
tip_twist_analysis_end_time = 4.0  # analyze the response through this time [s]
tip_twist_analysis_peak_threshold_fraction = 1e-6
animation_time_step = 0.01              # simulated seconds between frames, as in Pazy gust
animation_frames = 150                  # fallback maximum if animation_time_step=nothing
animation_fps = 30                      # same requested FPS as the AeroBeams example
structure_backend = :gr                 # AeroBeams' animation-compatible renderer
structure_camera = (45,45)             # AeroBeams oblique view [azimuth, elevation] in degrees
structure_surface_alpha = 0.5           # airfoil opacity: smaller = more transparent, 1 = opaque
structure_axis_linewidth = 2.5          # emphasize the beam elastic axis through the blue wing
show_clamped_root = true                # AeroBeams clamp symbols, independent of load arrows
wake_camera = (45,30)                  # high oblique view: (azimuth, elevation) [deg]
show_force_vectors = false              # F1A lift arrows (wake GIF keeps full force vectors)
show_moment_vectors = false              # M3A torsional arrows about the elastic axis
force_vector_scale = 1.0                # AeroBeams size multiplier for both load symbols

# Identify the flight condition in all output filenames (e.g. aoa3_V50).
# Decimal/negative values use "p"/"m": aoa2p5_V50, aoam3_V50.
function filename_number(value)
    text = replace(string(round(value; digits=3)),r"\.0$" => "")
    return replace(text,"." => "p","-" => "m")
end
output_directory = joinpath(@__DIR__,"pazy_wing_boundary", "S$(filename_number(rad2deg(sweepAngle)))",
    "aoa$(filename_number(rad2deg(angle_of_attack)))",
    "V$(filename_number(airspeed))")
mkpath(output_directory)
case_suffix = "aoa$(filename_number(rad2deg(angle_of_attack)))_V$(filename_number(airspeed))"

# Solve, then generate the AeroBeams deformation and UVLM wake GIFs.
result = solve!(create_PazyUVLMProblem(;mesh,sweepAngle,useAePW3Matrices,withWingtipRod,
    beamWingtipRod,nElementsWingtipRod,tipMassConfig,
    tipRodInertiaCorrection,
    airspeed,density,angle_of_attack,sideslip,
    initial_airspeed_fraction,airspeed_ramp_duration,
    duration,settling_time,
    chordwise_panels,spanwise_panels,time_step_chords,
    symmetric_wing,maximum_wake_rows,
    core_radius,wake_shedding_fraction,aerodynamic_interaction,
    save_uvlm_history,uvlm_save_frequency,
    newton_maximum_iterations,newton_absolute_tolerance,
    newton_relative_tolerance,newton_display_iterations,
    newton_always_update_jacobian,
    structural_integration,generalized_alpha_rho_inf,
    perturbation_amplitude,perturbation_duration,animation_frames,
    progress_frequency,animation_time_step,
    save_animation_history=generate_animations,
    save_structural_history=generate_animations,
    save_aerodynamic_load_history=generate_animations,
    coupling_scheme,surface_velocity,
    coupling_maximum_iterations,coupling_relaxation,
    coupling_geometry_tolerance,coupling_load_tolerance,
    coupling_display_iterations)).results
if generate_animations
    animations = save_animations(
        result;
        output_directory,
        case_suffix,
        fps=animation_fps,
        structure_backend,
        structure_camera,
        structure_surface_alpha,
        structure_axis_linewidth,
        show_clamped_root,
        wake_camera,
        show_force_vectors,
        show_moment_vectors,
        force_vector_scale
    )
end
if generate_time_history_plot
    tip_time_history_plot = save_tip_time_histories(
        result;
        output_path=joinpath(output_directory,"pazy_tip_time_histories_$(case_suffix).png")
    )
end
if analyze_tip_twist
    analysis_end_index = searchsortedlast(result.time,tip_twist_analysis_end_time)
    tip_twist_growth_rate,tip_twist_frequency,tip_twist_omega =
        MovingBlockDamping.moving_block_damping(result.time[1:analysis_end_index],
            result.tip_twist_degrees[1:analysis_end_index];
            peak_threshold_fraction=tip_twist_analysis_peak_threshold_fraction)
    println("Wingtip twist moving-block growth rate [1/s]: ",tip_twist_growth_rate)
    println("Wingtip twist dominant frequency [Hz]: ",tip_twist_frequency)
    println("Wingtip twist angular frequency [rad/s]: ",tip_twist_omega)
    println("Wingtip twist damping ratio [%]: ",
        -100 * tip_twist_growth_rate / hypot(tip_twist_growth_rate,tip_twist_omega))
    mkpath(output_directory)
    Plots.savefig(Plots.current(),
        joinpath(output_directory,"pazy_tip_twist_moving_block_$(case_suffix).png"))
end
println("Final tip displacement [m]: ",last(result.tip_out_of_plane))
println("Final tip twist [deg]: ",last(result.tip_twist_degrees))
println("Maximum FSI iterations in one step: ",maximum(result.coupling_iterations))
# Applied startup sweep: result.airspeed_history
# Aerodynamic histories: result.aerodynamic_problem.results
# Fields: savedTimeVector, circulationOverTime, forceOverTime, momentOverTime.
# Forces/moments use UVLM axes and include only the explicitly modelled wing.
