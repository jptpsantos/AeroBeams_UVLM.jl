using Test
include(joinpath(@__DIR__,"..","src","shaft_trim.jl"))

@testset "Wing-propeller shaft trim" begin
    controls = (; azimuth_step_deg=30.0,simulated_revolutions=2,
        torque_tolerance_nm=2.0,thrust_tolerance_n=3.0)
    for constructor in (create_Bohnisch,create_Xu,create_Chang)
        mesh = (; propeller_radial_panels=3,propeller_chordwise_panels=2)
        # Fixed-pitch Bohnisch, the flat-blade Xu benchmark and a single Chang propeller
        case = constructor == create_Xu ? create_Xu(; mesh...,propeller_flat_pitch=true) :
               constructor == create_Bohnisch ? create_Bohnisch(; mesh...,trim_condition=nothing,tractor=false) :
               create_Chang(; mesh...,propeller_attachment_eta=0.83)
        rotor = only(case.propellers)
        windmilling = trim_propeller(case; condition=:windmilling,controls...)
        thrusting = trim_propeller(case; condition=:thrusting,target_thrust_n=300.0,controls...)
        @test abs(windmilling.loads.mean_torque_nm) <= controls.torque_tolerance_nm
        @test abs(thrusting.loads.mean_thrust_n - 300) <= controls.thrust_tolerance_n
        @test thrusting.motor_power_w > 0
        for result in (windmilling,thrusting)
            @test propeller_angular_speed(result.rotor,case.operating_condition) ≈
                  result.loads.omega_radps
            if rotor.speed_model == :fixed_rpm
                @test result.assumption == :constant_rpm
                @test result.loads.rpm ≈ rotor.rpm
                @test result.rotor.blade_twists ≈
                      rotor.blade_twists .+ deg2rad(result.pitch_offset_deg)
            elseif constructor == create_Xu
                @test result.assumption == :constant_advance_ratio
                @test result.loads.advance_ratio ≈ 1.96
                @test result.rotor.advance_ratio ≈ 1.96
                @test maximum(result.rotor.blade_twists) == minimum(result.rotor.blade_twists)
            else
                @test result.assumption == :constant_pitch
                @test result.rotor.blade_twists == rotor.blade_twists
            end
        end
    end
    benchmarkRotor = only(xu_trim_case().propellers)
    @test (benchmarkRotor.radial_panels,benchmarkRotor.chordwise_panels) == (12,5)
    @test_throws ArgumentError trim_propeller(create_Bohnisch(); condition=:thrusting)
end
