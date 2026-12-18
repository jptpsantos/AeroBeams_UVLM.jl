# Bohnisch wing–propeller case: edit the run settings in this file.
# Lengths in metres, time in seconds, angles in degrees.
# The trimmed blade pitch comes from data/bohnisch_tractor_trim.csv (installed
# tractor rotor at 2,500 rpm, 100-150 m/s, from run_bohnisch_tractor_trim.jl).

# Return a fresh set of editable settings for one Bohnisch case.
function bohnisch_case_defaults()
    # 1. Wing geometry, mesh and discretization
    wing = (;
        semispan_m=5.7,
        chord_m=1.25,
        elastic_axis_fraction=0.35,
        center_of_mass_fraction=0.46,
        structural_elements=20,
        spanwise_panels=20,
        chordwise_panels=5,
        inactive_stiffness_multiplier=1.0e3,
        symmetric=false # Wing + wing-wake images across y=0 (X-Z plane); propellers are not mirrored.
    )

    # 2. Propeller geometry, mesh, installation and speed
    propeller = (;
        radius_m=0.9,
        blade_count=4,
        blade_chord_m=0.27,
        tractor=true,# Apply the forward pylon and rotor-hub offsets.
        radial_panels=5,
        chordwise_panels=5,
        # Root=0 and tip=1. Attachment node = round(eta*structural_elements)+1.
        attachment_eta=0.5,
        # Rotor speed: fixed RPM.
        rpm=2500.0,
        # Blade pitch: :windmilling or :thrusting takes beta75 from the trim
        # table at the freestream speed (tractor, 2500 rpm, 100-150 m/s only).
        # nothing runs at the fixed beta75_deg below.
        trim_condition=:windmilling,
        beta75_deg=40.0 # Blade angle at 0.75R, used only when trim_condition = nothing.
    )

    # 3. Flow condition and simulation time
    simulation = (;
        freestream_speed_mps=130.0,
        air_density_kgpm3=1.225,
        angle_of_attack_deg=0.0,
        sideslip_deg=0.0,
        azimuth_step_deg=5.0,# Rotor angle advanced per time step.
        end_time_s=0.001,# Short smoke run; increase for response studies.
        interaction_on=true,# Wing–propeller aerodynamic interaction.
        # :total: full aerodynamic load on the undeformed wing from t = 0.
        # :perturbation: as chang_linear_aeroelastic, the structure is held until
        # impulse_start_s, then carries the aerodynamic load minus its mean over the
        # trim_average_revolutions before impulse_start_s (plus the impulse).
        # :trimmed_total: the structure is moved to its static deflection under the mean
        # full load (static_deflection_updates updates), then released at
        # impulse_start_s under the full aerodynamic load (plus the impulse).
        structural_load=:total
    )

    # 4. Aerodynamic finite core
    aerodynamic = (;
        # A number selects a fixed radius in metres. nothing uses
        # max(segment_core_factor * segment length, chord_core_factor * chord).
        core_radius_m=nothing,
        segment_core_factor=0.5,# Value of the trim table; fixed-pitch runs used 0.05.
        chord_core_factor=0.02
    )

    # 5. Retained wake length (one row is shed per time step)
    wake = (;
        wing_chords=0.85,# Wake length in mean wing chords (25 rows at 130 m/s, as in the trim table).
        propeller_revolutions=0.5 # Wake length in rotor revolutions (36 rows, as in the trim table).
    )

    # 6. Structural time integration
    integration = (;
        time_integrator=:newmark_beta,# or :generalized_alpha
        newmark_alpha=0.05,
        generalized_alpha_rho_infinity=1.0
    )

    # 7. Partitioned aeroelastic coupling
    coupling = (;
        scheme=:loose_explicit,# or :implicit_predictor_corrector
        maximum_iterations=10,
        state_tolerance=1.0e-5,
        load_tolerance=1.0e-2,
        equilibrium_tolerance=1.0e-10,
        coupled_equilibrium_tolerance=1.0e-5,
        relaxation=0.5,
        # UVLM surface velocity: :finite_difference (accepted-to-trial surface difference)
        # or :analytic (exact vertex velocities from the integrator state velocity).
        surface_velocity=:finite_difference
    )

    # 8. Wing and rotor structural properties (SI units)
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

    # 9. Pylon pitch-moment impulse (sin^2 pulse)
    excitation = (;
        impulse_propeller_indices=[1],
        impulse_magnitude_nm=0.0,# Peak pitch moment per selected propeller; 0 gives the unperturbed response.
        impulse_start_s=0.1,# :perturbation and :trimmed_total: also the end of the trim phase.
        trim_average_revolutions=1.0,# Rotor revolutions averaged into each trim load.
        static_deflection_updates=3,# :trimmed_total: static deflection updates, K q = mean load.
        deflection_ramp_revolutions=1.0,# :trimmed_total: rotor revolutions of each deflection ramp.
        impulse_duration_s=0.15
    )

    return (; wing,propeller,simulation,aerodynamic,wake,integration,coupling,structural,excitation)
end

const BOHNISCH_TRIM_CSV = joinpath(@__DIR__,"data","bohnisch_tractor_trim.csv")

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

"""
    create_Bohnisch(parameters=bohnisch_case_defaults(); keywords...)

Build the Bohnisch case from its settings. The keywords override the mesh,
attachment and rotor settings of `parameters`. With a `trim_condition`, beta75
comes from the trim table at the freestream speed.
"""
function create_Bohnisch(parameters=bohnisch_case_defaults();
    inactive_stiffness_multiplier::Real=parameters.wing.inactive_stiffness_multiplier,
    element_count::Integer=parameters.wing.structural_elements,
    wing_spanwise_panels::Integer=element_count,
    wing_chordwise_panels::Integer=parameters.wing.chordwise_panels,
    propeller_radial_panels::Integer=parameters.propeller.radial_panels,
    propeller_chordwise_panels::Integer=parameters.propeller.chordwise_panels,
    propeller_attachment_eta::Real=parameters.propeller.attachment_eta,
    propeller_rpm::Real=parameters.propeller.rpm,
    propeller_beta75_deg::Real=parameters.propeller.beta75_deg,
    trim_condition::Union{Nothing,Symbol}=parameters.propeller.trim_condition,
    tractor::Bool=parameters.propeller.tractor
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

    structural = parameters.structural
    root_chord = tip_chord = parameters.wing.chord_m
    span = parameters.wing.semispan_m
    isfinite(root_chord) && root_chord > 0 && isfinite(span) && span > 0 ||
        throw(ArgumentError("Bohnisch wing chord and semispan must be finite and positive"))
    span_nodes = collect(range(0.0,span; length=element_count + 1))
    semichord = root_chord / 2
    elasticAxis = 2 * (parameters.wing.elastic_axis_fraction - 0.5)
    center_of_mass = 2 * (parameters.wing.center_of_mass_fraction - 0.5)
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
            elastic_axis_fraction=parameters.wing.elastic_axis_fraction
        )
    )

    radius = parameters.propeller.radius_m
    isfinite(radius) && radius > 0 && isfinite(parameters.propeller.blade_chord_m) &&
        parameters.propeller.blade_chord_m > 0 && parameters.propeller.blade_count > 0 ||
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
        blades=parameters.propeller.blade_count,
        blade_chord=parameters.propeller.blade_chord_m,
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

    operating_condition = operating_condition_from(parameters)
    aerodynamic = (;
        spanwise_panels=wing_spanwise_panels,
        chordwise_panels=wing_chordwise_panels,
        mirror=false,
        symmetric=parameters.wing.symmetric
    )
    solver_options = solver_options_from(parameters)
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
