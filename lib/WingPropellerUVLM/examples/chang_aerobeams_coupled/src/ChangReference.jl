"""
Chang reference data for the nonlinear AeroBeams wing–propeller project.

This module owns the tabulated Chang wing/pylon/rotor data
and the reference reduced-support blocks used by the nonlinear model. Case
settings come from chang_aerobeams_case.jl (only its wing, propeller,
simulation, aerodynamic, wake and structural groups are read here). The Chang
model parameters and structural matrices are the same files used by
chang_linear_aeroelastic, so both projects share one Chang definition.
"""
module ChangReference

using LinearAlgebra
using StaticArrays
using WingPropellerUVLM:
    Uniform,Freestream,Reference,get_nodal_properties_chang,linear_interpolate_1d,
    assemble_wing_propeller_structure,beam_constitutive_matrix

export resolve_chang_reference,build_chang_reference,
    ChangReferenceModel,chang_constitutive_matrix_at_eta,chang_wing_modal_frequencies

include(joinpath(@__DIR__,"..","..","chang_linear_aeroelastic","src","chang_model_parameters.jl"))
include(joinpath(@__DIR__,"..","..","chang_linear_aeroelastic","src","chang_structural_model.jl"))

"""
    resolve_chang_reference(defaults)

Resolve automatic wake rows and the damping reference frequency, validate,
and return one complete nested NamedTuple. No environment variables are read.
"""
function resolve_chang_reference(defaults)
    defaults = deepcopy(defaults)
    (; wing,propeller,simulation,aerodynamic,structural) = defaults
    wakeDefaults = defaults.wake
    # Wing wake rows: given directly, from rows per chordwise panel, or from the
    # wake length in mean wing chords convected at the freestream speed
    wingRows = if !isnothing(get(wakeDefaults,:maximum_rows_wing,nothing))
        wakeDefaults.maximum_rows_wing
    elseif !isnothing(get(wakeDefaults,:wing_rows_per_chord_panel,nothing))
        wakeDefaults.wing_rows_per_chord_panel * wing.chordwise_panels
    else
        # Rotor speed at the airspeed with the advance ratio of the trim speed
        rotorSpeed = simulation.freestream_speed_mps * (propeller.rotation_rpm * 2pi / 60) /
                     propeller.trim_speed_mps
        timeStep = something(get(get(defaults,:solver,(;)),:time_step_s,nothing),
            deg2rad(simulation.azimuth_step_deg) / rotorSpeed)
        meanChord = (wing.root_chord_m + wing.tip_chord_m) / 2
        wakeRows = wakeDefaults.wing_chords * meanChord / (simulation.freestream_speed_mps * timeStep)
        isfinite(wakeRows) && wakeRows >= 0 || error(
            "Wing wake rows from wing_chords need a positive airspeed, time step and chord")
        max(1,ceil(Int,wakeRows))
    end
    propellerRows =
        isnothing(get(wakeDefaults,:maximum_rows_propeller,nothing)) ?
        ceil(Int,360 * wakeDefaults.retained_revolutions_propeller / simulation.azimuth_step_deg) :
        wakeDefaults.maximum_rows_propeller
    wake = merge(wakeDefaults,(; maximum_rows_wing=wingRows,maximum_rows_propeller=propellerRows))
    referenceFrequency =
        isnothing(structural.damping_reference_frequency_hz) ?
        structural.pitch_frequency_hz : structural.damping_reference_frequency_hz
    structural = merge(structural,(; damping_reference_frequency_hz=referenceFrequency))
    config = (; wing,propeller,simulation,aerodynamic,wake,structural)
    validate_chang_reference(config)
    return config
end

function validate_chang_reference(config)
    wing,prop,sim,aero = config.wing,config.propeller,config.simulation,config.aerodynamic
    for (label,value) in (
        ("Wing root chord",wing.root_chord_m),("Wing tip chord",wing.tip_chord_m),
        ("Wing span",wing.span_m),("Propeller radius",prop.radius_m),
        ("Propeller chord",prop.chord_m),("Rotation speed",prop.rotation_rpm),
        ("Trim reference speed",prop.trim_speed_mps),("Airspeed",sim.freestream_speed_mps),
        ("Air density",sim.air_density_kgpm3),("Azimuth step",sim.azimuth_step_deg),
        ("End time",sim.end_time_s),("Core radius",aero.core_radius_m),
        ("Wing wake rows",config.wake.maximum_rows_wing),
        ("Propeller wake rows",config.wake.maximum_rows_propeller))
        isfinite(value) && value > 0 || error("$label must be finite and positive")
    end
    for (label,value) in (
        ("Wing spanwise panels",wing.spanwise_panels),("Wing chordwise panels",wing.chordwise_panels),
        ("Number of blades",prop.blades),("Blade radial panels",prop.radial_panels),
        ("Blade chordwise panels",prop.chordwise_panels))
        value > 0 || error("$label must be positive")
    end
    isempty(prop.attachment_eta) && error("At least one propeller attachment is required")
    all(0.0 .<= prop.attachment_eta .<= 1.0) || error("Propeller attachment eta values must be between 0 and 1")
    length(unique(prop.attachment_eta)) == length(prop.attachment_eta) ||
        error("Propeller attachment eta values must be unique")
    sim.near_field_force_model == :imperial ||
        error("The nonlinear interface uses the corrected :imperial near-field forces")
    0 <= aero.elastic_axis_fraction <= 1 || error("Elastic-axis fraction must lie in [0,1]")
    isfinite(aero.hub_load_arm_factor) && aero.hub_load_arm_factor >= 0 ||
        error("Hub load-arm factor must be finite and nonnegative")
    isfinite(config.wake.retained_revolutions_propeller) &&
        config.wake.retained_revolutions_propeller >= 0 ||
        error("Propeller retained wake revolutions must be finite and nonnegative")
    return nothing
end

"""Finite-core law and load reference points in the aerodynamic frame A=U."""
function chang_aerodynamic_options(config)
    (; core_radius_m,hub_load_arm_factor,elastic_axis_fraction) = config.aerodynamic
    pylonLength = config.structural.pylon_length_m
    radius = Float64(core_radius_m)
    return (;
        core_radius_m,elastic_axis_fraction,
        finite_core=(chordLength,segmentLength) -> radius,
        # Pivot on the wing elastic axis; physical hub one pylon length
        # upstream; the reduced modal load point at the assumed-mode arm.
        propeller_pivot_offset_A=SVector(0.0,0.0,0.0),
        physical_hub_center_A=SVector(-pylonLength,0.0,0.0),
        load_center_A=SVector(-hub_load_arm_factor * pylonLength,0.0,0.0),
        maximum_wake_rows_wing=config.wake.maximum_rows_wing,
        maximum_wake_rows_propeller=config.wake.maximum_rows_propeller
    )
end

"""Resolved settings, derived reference data and reference structural blocks."""
struct ChangReferenceModel{C,P,S,A}
    config::C
    parameters::P
    structural::S
    aerodynamic_options::A
end

"""Build reference data from a resolved configuration (see resolve_chang_reference)."""
function build_chang_reference(config)
    config = deepcopy(config)
    validate_chang_reference(config)
    parameters = build_chang_model_parameters(config)
    structural = assemble_structural_model(parameters)
    return ChangReferenceModel(config,parameters,structural,chang_aerodynamic_options(config))
end

end
