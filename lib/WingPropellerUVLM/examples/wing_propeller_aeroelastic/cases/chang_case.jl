const CHANG_EXAMPLE_DIRECTORY = normpath(joinpath(@__DIR__,"..","..","chang_linear_aeroelastic"))

if !isdefined(@__MODULE__,:ChangAeroelastic)
    include(joinpath(CHANG_EXAMPLE_DIRECTORY,"src","ChangAeroelastic.jl"))
end

"""Map the validated Chang tables into the common physical case interface."""
function create_Chang(
    defaults=ChangAeroelastic.chang_case_defaults();
    env=Dict{String,String}(),
    element_count::Integer=defaults.wing.spanwise_panels,
    wing_spanwise_panels::Integer=element_count,
    wing_chordwise_panels::Integer=defaults.wing.chordwise_panels,
    propeller_radial_panels::Integer=defaults.propeller.radial_panels,
    propeller_chordwise_panels::Integer=defaults.propeller.chordwise_panels,
    propeller_attachment_eta=defaults.propeller.attachment_eta,
    propeller_advance_ratio=nothing
)
    element_count > 0 || throw(ArgumentError("element_count must be positive"))
    wing_spanwise_panels > 0 || throw(ArgumentError(
        "wing_spanwise_panels must be positive"
    ))
    wing_chordwise_panels > 0 || throw(ArgumentError(
        "wing_chordwise_panels must be positive"
    ))
    propeller_radial_panels > 0 || throw(ArgumentError(
        "propeller_radial_panels must be positive"
    ))
    propeller_chordwise_panels > 0 || throw(ArgumentError(
        "propeller_chordwise_panels must be positive"
    ))
    attachment_eta =
        propeller_attachment_eta isa Real ?
        [Float64(propeller_attachment_eta)] : collect(Float64,propeller_attachment_eta)
    all(eta -> isfinite(eta) && 0 <= eta <= 1,attachment_eta) ||
        throw(ArgumentError("every propeller attachment eta must lie in [0, 1]"))
    configuredDefaults = merge(
        defaults,
        (;
            wing=merge(
                defaults.wing,
                (;
                    spanwise_panels=Int(element_count),
                    chordwise_panels=Int(wing_chordwise_panels)
                )
            ),
            propeller=merge(
                defaults.propeller,
                (;
                    radial_panels=Int(propeller_radial_panels),
                    chordwise_panels=Int(propeller_chordwise_panels),
                    attachment_eta
                )
            )
        )
    )
    config = ChangAeroelastic.load_chang_configuration(configuredDefaults; env)
    parameters = ChangAeroelastic.build_chang_model_parameters(config)
    # Structural wing and propellers (assumed-mode pylon) as in chang_linear_aeroelastic;
    # here the wing gains its aerodynamic geometry and the rotors a constant advance ratio.
    structural = ChangAeroelastic.chang_structural_case(parameters)
    wing = merge(structural.wing,(;
        geometry=(;
            root_chord=config.wing.root_chord_m,
            tip_chord=config.wing.tip_chord_m,
            xle_root=parameters.xle[1],
            xle_tip=parameters.xle[2],
            elastic_axis_fraction=config.aerodynamic.elastic_axis_fraction
        )
    ))

    trimAngularSpeed = config.propeller.rotation_rpm * 2pi / 60
    referenceAdvanceRatio = pi * config.propeller.trim_speed_mps /
                            (trimAngularSpeed * parameters.R_prop)
    advance_ratio = something(propeller_advance_ratio,referenceAdvanceRatio)
    isfinite(advance_ratio) && advance_ratio != 0 || throw(ArgumentError(
        "propeller_advance_ratio must be finite and nonzero"
    ))
    propellers = [
        merge(propeller,(;
            blades=parameters.Nb_prop,
            blade_chord=parameters.c_prop,
            radial_panels=parameters.ns_prop,
            chordwise_panels=parameters.nc_prop,
            blade_twists=copy(parameters.blade_twists_prop),
            speed_model=:constant_advance_ratio,
            advance_ratio
        ))
        for propeller in structural.propellers
    ]
    operating_condition = (;
        freestream_speed=parameters.Vinf,
        air_density=parameters.ref.rho,
        angle_of_attack=parameters.alpha,
        sideslip=config.simulation.sideslip_deg * pi / 180
    )
    aerodynamic = (;
        spanwise_panels=wing_spanwise_panels,
        chordwise_panels=wing_chordwise_panels,
        mirror=parameters.mirror_wing,
        symmetric=parameters.symmetric_wing
    )
    solver_options = (;
        time_integrator=config.integration.time_integrator,
        coupling_scheme=config.coupling.scheme
    )
    return (; wing,propellers,operating_condition,aerodynamic,solver_options,
        legacy_config=config,legacy_parameters=parameters)
end
