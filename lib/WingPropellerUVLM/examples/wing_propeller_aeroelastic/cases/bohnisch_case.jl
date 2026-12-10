# Edit bohnisch_case_defaults() to configure the Bohnisch aeroelastic runner.
# Scheduled pitch uses the installed tractor trim at 2,500 rpm and 100-150 m/s.

function bohnisch_case_defaults()
    # 1. Reference configuration
    configuration = :bohnisch

    # 2. Wing structural and aerodynamic discretization
    wing = (;
        semispan_m=5.7,
        chord_m=1.25,
        elastic_axis_fraction=0.35,
        center_of_mass_fraction=0.46,
        structural_elements=20,
        spanwise_panels=20,
        chordwise_panels=5,
        inactive_stiffness_multiplier=1.0e3
    )

    # 3. Propeller discretization, installation, and operating parameter
    propeller = (;
        radius_m=0.9,
        blade_count=4,
        blade_chord_m=0.27,
        tractor=true, # Apply the forward pylon and rotor-hub offsets.
        radial_panels=5,
        chordwise_panels=5,
        # Root=0 and tip=1. `nothing` retains the reference station.
        # Direct attachment node = round(eta*structural_elements)+1.
        attachment_eta=nothing,
        rpm=2500.0,
        beta75_deg=nothing, # Enter a value to run at fixed pitch.
        # The schedule was computed for the default installed geometry.
        trim_condition=:windmilling # or :thrusting. Use nothing for fixed pitch.
    )

    # 4. Flow condition and simulation time
    simulation = (;
        # `nothing` retains the corresponding reference-case value.
        freestream_speed_mps=130.0,
        air_density_kgpm3=1.225,
        angle_of_attack_deg=0.0,
        sideslip_deg=0.0,
        # Unless time_step_s is provided, dt follows the fastest rotor.
        azimuth_step_deg=5.0,
        time_step_s=nothing,
        end_time_s=0.001,# Short smoke run; increase for response studies.
        interaction_on=true
    )

    # 5. Aerodynamic finite core
    aerodynamic = (;
        # A numeric value selects a fixed radius in metres. `nothing` uses
        # max(segment_core_factor*segment_length, chord_core_factor*chord).
        core_radius_m=nothing,
        segment_core_factor=nothing, # 0.5 for scheduled trim, 0.05 for fixed pitch.
        chord_core_factor=0.02
    )

    # 6. Retained wake length
    wake = (;
        retained_revolutions=1.0,
        maximum_rows_wing=nothing, # Scheduled default is five rows per wing chordwise panel.
        maximum_rows_propeller=nothing # Scheduled default is 36 rows.
    )

    # 7. Structural time integration
    integration = (;
        time_integrator=:newmark_beta,# or :generalized_alpha
        newmark_alpha=0.05,
        generalized_alpha_rho_infinity=1.0
    )

    # 8. Partitioned aeroelastic coupling
    coupling = (;
        scheme=:loose_explicit,# or :implicit_predictor_corrector
        maximum_iterations=10,
        state_tolerance=1.0e-5,
        load_tolerance=1.0e-2,
        equilibrium_tolerance=1.0e-10,
        coupled_equilibrium_tolerance=1.0e-5,
        relaxation=0.5
    )

    # 9. Wing and rotor structural properties (SI units)
    structural = (;
        wing_mass_per_length=18.0,
        wing_torsional_inertia_per_length=4.5,
        wing_out_of_plane_EI=2.09e6,
        wing_GJ=2.7e5,
        wing_stiffness_damping_coefficient=0.001,
        rotor_mass_kg=8.8,
        motor_mass_kg=25.0,
        spin_inertia_kgm2=2.38,
        transverse_inertia_kgm2=4.85,
        pitch_stiffness_nm_per_rad=65000.0,
        yaw_stiffness_nm_per_rad=65000.0,
        propeller_damping_ratio=0.0,
        pivot_from_ea_m=-0.2,
        rotor_cg_from_pivot_m=-0.4,
        motor_cg_from_pivot_m=-0.3
    )

    return (;
        configuration,
        wing,
        propeller,
        simulation,
        aerodynamic,
        wake,
        integration,
        coupling,
        structural
    )
end

const BOHNISCH_TRIM_CSV = joinpath(@__DIR__,"..","output","bohnisch_tractor_trim_100_150",
    "bohnisch_tractor_trim.csv")

function load_bohnisch_trim(condition)
    condition in (:windmilling,:thrusting) ||
        throw(ArgumentError("Bohnisch trim condition must be :windmilling or :thrusting"))
    rows = NamedTuple[]
    for line in Iterators.drop(eachline(BOHNISCH_TRIM_CSV),1)
        fields = split(line,',')
        fields[2] == string(condition) || continue
        push!(rows,(; speed=parse(Float64,fields[1]),pitch=parse(Float64,fields[3]),
            rpm=parse(Float64,fields[4])))
    end
    sort!(rows; by=r -> r.speed)
    length(rows) >= 2 && all(>(0),diff(getproperty.(rows,:speed))) ||
        error("Bohnisch trim data must contain at least two distinct speeds")
    return rows
end

"""Set freestream speed and update scheduled collective pitch before assembling the model."""
function case_at_airspeed(case,speed)
    operating_condition = merge(case.operating_condition,(; freestream_speed=speed))
    case = merge(case,(; operating_condition))
    trim = get(case,:trim,nothing)
    isnothing(trim) && return case

    speeds = getproperty.(trim.rows,:speed)
    first(speeds) <= speed <= last(speeds) || throw(ArgumentError(
        "Bohnisch trim is available from $(first(speeds)) to $(last(speeds)) m/s"
    ))
    index = searchsortedlast(speeds,speed)
    lower = trim.rows[index]
    pitch = lower.pitch
    if speed != lower.speed
        upper = trim.rows[index+1]
        pitch += (upper.pitch-lower.pitch) * (speed-lower.speed) / (upper.speed-lower.speed)
    end
    rotor = only(case.propellers)
    blade_twists = rotor.blade_twists .+ deg2rad(pitch-rotor.beta75_deg)
    return merge(case,(; propellers=[merge(rotor,(; beta75_deg=pitch,blade_twists))]))
end

create_Bohnisch(; trim_condition=nothing,tractor=!isnothing(trim_condition),kwargs...) =
    create_Bohnisch(bohnisch_case_defaults(); trim_condition,tractor,kwargs...)

"""Build the Bohnisch case from editable settings or explicit keyword overrides."""
function create_Bohnisch(defaults;
    inactive_stiffness_multiplier::Real=something(defaults.wing.inactive_stiffness_multiplier,1.0e3),
    element_count::Integer=defaults.wing.structural_elements,
    wing_spanwise_panels::Integer=element_count,
    wing_chordwise_panels::Integer=defaults.wing.chordwise_panels,
    propeller_radial_panels::Integer=defaults.propeller.radial_panels,
    propeller_chordwise_panels::Integer=defaults.propeller.chordwise_panels,
    propeller_attachment_eta::Real=something(defaults.propeller.attachment_eta,0.5),
    propeller_rpm::Real=something(defaults.propeller.rpm,2500.0),
    propeller_beta75_deg::Real=something(defaults.propeller.beta75_deg,40.0),
    trim_condition::Union{Nothing,Symbol}=isnothing(defaults.propeller.beta75_deg) ?
        defaults.propeller.trim_condition : nothing,
    tractor::Bool=defaults.propeller.tractor
)
    inactive_stiffness_multiplier >= 1 || throw(ArgumentError(
        "inactive_stiffness_multiplier must be at least one"
    ))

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
    isfinite(propeller_rpm) && propeller_rpm > 0 || throw(ArgumentError(
        "propeller_rpm must be finite and positive"
    ))
    isfinite(propeller_beta75_deg) || throw(ArgumentError(
        "propeller_beta75_deg must be finite"
    ))

    structural = defaults.structural
    root_chord = tip_chord = defaults.wing.chord_m
    span = defaults.wing.semispan_m
    isfinite(root_chord) && root_chord > 0 && isfinite(span) && span > 0 ||
        throw(ArgumentError("Bohnisch wing chord and semispan must be finite and positive"))
    span_nodes = collect(range(0.0,span; length=element_count + 1))
    semichord = root_chord / 2
    elasticAxis = 2 * (defaults.wing.elastic_axis_fraction - 0.5)
    center_of_mass = 2 * (defaults.wing.center_of_mass_fraction - 0.5)
    cg_offset_chord = (center_of_mass - elasticAxis) * semichord
    EI = structural.wing_out_of_plane_EI
    GJ = structural.wing_GJ

    # The reduced reference contains out-of-plane bending and torsion. The full
    # beam's in-plane bending and axial coordinates are suppressed with a
    # configurable finite stiffness ratio, not an extreme sentinel value.
    wing = (;
        span_nodes,
        stiffness=(;
            EA=inactive_stiffness_multiplier * EI / span^2,
            EI_in_plane=inactive_stiffness_multiplier * EI,
            EI_out_of_plane=EI,
            EI_coupling=0.0,
            GJ
        ),
        mass_model=:consistent_distributed,
        inertia=(;
            mass_per_length=structural.wing_mass_per_length,
            torsional_inertia_per_length=structural.wing_torsional_inertia_per_length,
            cg_offset_chord
        ),
        damping=(; stiffness_coefficient=structural.wing_stiffness_damping_coefficient),
        boundary_conditions=(;
            constrained_nodes=[1],
            constrained_local_dofs=collect(1:6)
        ),
        geometry=(;
            root_chord,
            tip_chord,
            xle_root=0.0,
            xle_tip=0.0,
            elastic_axis_fraction=defaults.wing.elastic_axis_fraction
        )
    )

    radius = defaults.propeller.radius_m
    isfinite(radius) && radius > 0 && isfinite(defaults.propeller.blade_chord_m) &&
        defaults.propeller.blade_chord_m > 0 && defaults.propeller.blade_count > 0 ||
        throw(ArgumentError("Bohnisch rotor radius, blade chord, and blade count must be positive"))
    spin_inertia = structural.spin_inertia_kgm2
    transverse_inertia = structural.transverse_inertia_kgm2
    pitch_stiffness = structural.pitch_stiffness_nm_per_rad
    yaw_stiffness = structural.yaw_stiffness_nm_per_rad
    rotor_mass = structural.rotor_mass_kg
    motorMass = structural.motor_mass_kg
    rotorCg = structural.rotor_cg_from_pivot_m
    motorCg = structural.motor_cg_from_pivot_m
    totalMass = rotor_mass + motorMass
    pitch_first_moment = rotor_mass * rotorCg + motorMass * motorCg
    propellerToEaOffset = structural.pivot_from_ea_m
    pitch_cross_inertia = transverse_inertia + propellerToEaOffset * pitch_first_moment
    wing_pitch_first_moment = pitch_first_moment + propellerToEaOffset * totalMass
    wing_pitch_inertia =
        transverse_inertia +
        propellerToEaOffset^2 * totalMass +
        2 * propellerToEaOffset * pitch_first_moment

    radial_panels = propeller_radial_panels
    _,_,blade_twists_degrees = get_nodal_properties(Int(radial_panels))
    # The reference twist distribution is zero at 0.75R. Adding beta75 as a
    # collective offset therefore sets the requested blade angle at 0.75R.
    # UVLM measures the chord angle from the axial direction of the blade grid.
    blade_twists = deg2rad.(blade_twists_degrees .+ (propeller_beta75_deg - 90))
    propellers = [(;
        attachment_node=attachment_node_from_span_fraction(
            element_count,
            propeller_attachment_eta
        ),
        radius,
        blades=defaults.propeller.blade_count,
        blade_chord=defaults.propeller.blade_chord_m,
        radial_panels,
        chordwise_panels=propeller_chordwise_panels,
        blade_twists,
        beta75_deg=Float64(propeller_beta75_deg),
        mass=totalMass,
        spin_inertia,
        pitch_inertia=transverse_inertia,
        yaw_inertia=transverse_inertia,
        pitch_stiffness,
        yaw_stiffness,
        damping_ratio=structural.propeller_damping_ratio,
        pitch_first_moment,
        yaw_first_moment=0.0,
        pitch_cross_inertia,
        yaw_cross_inertia=0.0,
        wing_pitch_first_moment,
        wing_yaw_first_moment=0.0,
        wing_pitch_inertia,
        wing_yaw_inertia=0.0,
        speed_model=:fixed_rpm,
        rpm=Float64(propeller_rpm)
    )]

    operating_condition = (;
        freestream_speed=something(defaults.simulation.freestream_speed_mps,130.0),
        air_density=something(defaults.simulation.air_density_kgpm3,1.225),
        angle_of_attack=deg2rad(something(defaults.simulation.angle_of_attack_deg,0.0)),
        sideslip=deg2rad(something(defaults.simulation.sideslip_deg,0.0))
    )
    aerodynamic = (;
        spanwise_panels=wing_spanwise_panels,
        chordwise_panels=wing_chordwise_panels,
        mirror=false,
        symmetric=false
    )
    solver_options = (;
        time_integrator=:newmark_beta,
        coupling_scheme=:implicit_predictor_corrector
    )
    if tractor
        aerodynamic = merge(aerodynamic,(;
            pivot_offset=SVector(propellerToEaOffset,0.0,0.0),
            hub_offset=SVector(rotorCg,0.0,0.0)))
    end
    case = (; wing,propellers,operating_condition,aerodynamic,solver_options)
    isnothing(trim_condition) && return case
    tractor || throw(ArgumentError("The Bohnisch trim schedule is for the tractor setup"))
    rows = load_bohnisch_trim(trim_condition)
    all(r -> r.rpm == propeller_rpm,rows) ||
        throw(ArgumentError("The Bohnisch trim schedule requires the tabulated rotor RPM"))
    case = merge(case,(; trim=(; condition=trim_condition,rows)))
    return case_at_airspeed(case,operating_condition.freestream_speed)
end
