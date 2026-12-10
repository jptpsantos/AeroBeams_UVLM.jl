module ChangThreadedWakeTests

# Standalone: julia --threads=4 --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/chang_threaded_wake.jl

using Test,StaticArrays,LinearAlgebra
import WingPropellerUVLM as W
const EXAMPLE = joinpath(@__DIR__,"..","examples","chang_linear_aeroelastic")
include(joinpath(EXAMPLE,"src","ChangAeroelastic.jl"))
const C = ChangAeroelastic

function wake_fixture()
    panels = map(((0.0,1.0,0.0,2),(1.0,2.0,0.0,3),(0.3,0.9,-0.7,2))) do spec
        lo,hi,shift,ns = spec
        grid = zeros(3,3,ns + 1)
        for j = 1:ns+1,i = 1:3
            y = lo + (hi - lo) * (j - 1) / ns
            x = shift + (i - 1) / 2
            grid[:,i,j] .= (x,y,0.02y + 0.01x * y)
        end
        W.grid_to_surface_panels(grid; fcore=(c,ds) -> 0.004)[3]
    end
    system = W.System(collect(panels); nw=[4,4,3])
    system.surfaces .= panels
    system.previous_surfaces .= panels
    system.reference[] = W.Reference(2.0,1.0,2.0,zeros(3),12.0)
    system.freestream[] = W.Freestream(12.0,0.04,0.01,SVector(0.01,-0.02,0.03))
    system.Γ .= range(0.2,0.8; length=length(system.Γ))
    for isurf in eachindex(system.surfaces)
        surface = system.surfaces[isurf]
        locations = vcat([W.bottom_left(surface[end,j]) for j in axes(surface,2)],
            [W.bottom_right(surface[end,end])])
        system.wake_shedding_locations[isurf] .= locations
        system.Vte[isurf] .= Ref(SVector(0.002,-0.001,0.003))
        for j in axes(system.wakes[isurf],2),i in axes(system.wakes[isurf],1)
            a,b = (i - 1) * SVector(0.09,0.004,0.015),i * SVector(0.09,0.004,0.015)
            left,right = W.bottom_left(surface[end,j]),W.bottom_right(surface[end,j])
            system.wakes[isurf][i,j] = W.WakePanel(
                left + a,right + a,left + b,right + b,0.004,0.4 + 0.01i + 0.02j)
        end
        fill!(system.V[isurf],SVector(-9.0,-8.0,-7.0))
    end
    return system
end

function reference_velocities!(system; kwargs...)
    W.get_wake_velocities!(system.V,system.surfaces,system.wakes,
        system.reference[],system.freestream[],system.Γ,
        kwargs[:additional_velocity],system.Vte,system.symmetric,
        kwargs[:repeated_points],kwargs[:nwake],system.surface_id,
        system.wake_finite_core,system.wake_shedding_locations,
        system.trailing_vortices,system.xhat[];
        interaction_id=kwargs[:interaction_id],interaction=kwargs[:interaction])
end

@testset "Serial and threaded wake vertices preserve the backend result" begin
    fixture = wake_fixture()
    repeated = W.repeated_trailing_edge_points(fixture.surfaces)
    @test !isempty(repeated) # Exercise shared-edge vertex exclusion.
    additional = r -> SVector(0.01r[2],0.02r[3],-0.01r[1])
    for rows in ([0,0,0],[1,1,1],[2,2,1],[4,4,3],[4,1,3],[1,4,3]),interaction in (false,true),
        images in (false,true),trailing in (false,true),shared_ids in (false,true)

        input = deepcopy(fixture)
        input.nwake .= rows
        input.symmetric .= [images,false,false]
        input.trailing_vortices .= trailing
        input.surface_id .= shared_ids ? [1,1,1] : [1,2,3]
        input.wake_finite_core .= [false,true,true]
        options = (; additional_velocity=additional,repeated_points=repeated,
            nwake=rows,interaction_id=[1,1,2],interaction)
        expected = deepcopy(input)
        reference_velocities!(expected; options...)
        @test all(group -> all(v -> all(isfinite,v),group),expected.V)
        let
            actual = deepcopy(input)
            C.threaded_wake_velocities!(actual,actual.freestream[]; options...)
            @test actual.V == expected.V
            @test actual.wakes == input.wakes
            @test actual.Γ == input.Γ
        end
        expected = deepcopy(input)
        W.advance_wake!(expected,expected.freestream[],0.001; options...)
        actual = deepcopy(input)
        C.advance_threaded_wake!(actual,actual.freestream[],0.001; options...)
        @test actual.V == expected.V
        @test actual.wakes == expected.wakes
        @test actual.nwake == expected.nwake
        @test actual.Γ == expected.Γ
    end
    input = deepcopy(fixture)
    input.nwake .= [4,4,3]
    expected = deepcopy(input)
    W.advance_wake!(expected,expected.freestream[],0.001)
    for _ = 1:4
        actual = deepcopy(input)
        fetch(Threads.@spawn C.advance_threaded_wake!(actual,actual.freestream[],0.001))
        @test actual.V == expected.V
        @test actual.wakes == expected.wakes
    end
    @test_throws ArgumentError C.advance_threaded_wake!(input,input.freestream[],0.0)
    @test_throws DimensionMismatch C.advance_threaded_wake!(input,input.freestream[],0.01; nwake=[1])
    @test_throws ArgumentError C.advance_threaded_wake!(input,input.freestream[],0.01; nwake=[5,4,3])
end

@testset "A shorter shared-edge wake is evaluated at the receiving coordinate" begin
    input = wake_fixture()
    input.nwake .= [4,1,3]
    input.Γ .= 0.0
    input.surface_id .= 1:3
    input.wake_finite_core .= true
    input.trailing_vortices .= false
    # Isolate induction from the short sending wake. The other wake panels
    # retain their geometry but carry zero circulation.
    for isurf in (1,3),I in CartesianIndices(input.wakes[isurf])
        panel = input.wakes[isurf][I]
        input.wakes[isurf][I] = W.WakePanel(panel.rtl,panel.rtr,panel.rbl,panel.rbr,
            W.get_core_size(panel),0.0)
    end
    I = CartesianIndex(4,3)
    rc = W.top_right(input.wakes[1][4,end])
    expected =
        W.freestream_velocity(input.freestream[]) +
        W.rotational_velocity(rc,input.freestream[],input.reference[]) +
        W.induced_velocity(rc,input.wakes[2]; nc=1,finite_core=true,
            symmetric=false,trailing_vortices=false,xhat=input.xhat[])
    options = (; additional_velocity=nothing,
        repeated_points=W.repeated_trailing_edge_points(input.surfaces),
        nwake=input.nwake,interaction_id=input.surface_id,interaction=true)
    reference = deepcopy(input)
    reference_velocities!(reference; options...)
    @test reference.V[1][I] ≈ expected rtol = 1e-14
    let
        actual = deepcopy(input)
        C.threaded_wake_velocities!(actual,actual.freestream[]; options...)
        @test actual.V[1][I] ≈ expected rtol = 1e-14
        @test actual.V == reference.V
    end
end

function small_configuration(directory)
    defaults = C.chang_case_defaults()
    defaults = merge(defaults,(; excitation=merge(defaults.excitation,
        (; impulse_start_s=0.003,impulse_duration_s=0.002,impulse_magnitude_nm=1.0))))
    return C.load_chang_configuration(
        defaults;
        env=Dict(
            "CHANG_WING_SPAN_PANELS" => "4","CHANG_WING_CHORD_PANELS" => "2",
            "CHANG_PROP_RADIAL_PANELS" => "2","CHANG_PROP_CHORD_PANELS" => "2",
            "CHANG_WAKE_ROWS_WING" => "3","CHANG_WAKE_ROWS_PROPELLER" => "4",
            "CHANG_END_TIME_S" => "0.01","CHANG_AZIMUTH_STEP_DEG" => "5",
            "CHANG_PLOT_RESULTS" => "false","CHANG_ANIMATE_WAKE" => "false",
            "CHANG_OUTPUT_DIR" => directory
        )
    )
end

@testset "Per-propeller wake capacities" begin
    mktempdir() do directory
        config = small_configuration(directory)
        config = merge(config,(; propeller=merge(config.propeller,
            (; attachment_eta=[0.4,0.8]))))
        model = C.build_chang_model(config)
        options = merge(model.aerodynamic_options,(; maximum_wake_rows_propeller=[0,2]))
        workspace = C.initialize_chang_uvlm(model.parameters,options)
        blades = config.propeller.blades
        @test workspace.nwake == [3; zeros(Int,blades); fill(2,blades)]
        @test size.(workspace.system.wakes,1) == workspace.nwake
        @test_throws ArgumentError C.initialize_chang_uvlm(model.parameters,
            merge(options,(; maximum_wake_rows_propeller=[-1,2])))
        @test_throws DimensionMismatch C.initialize_chang_uvlm(model.parameters,
            merge(options,(; maximum_wake_rows_propeller=[2])))
    end
end

@testset "Animation frames are recorded by the main Chang path" begin
    mktempdir() do directory
        model = C.build_chang_model(small_configuration(directory))
        workspace = C.build_chang_workspace(model)
        wake = C.chang_wake_context(workspace; interaction_on=model.config.simulation.interaction_on)
        function record(surfaces,wakes,rows,times,time)
            push!(surfaces,deepcopy(workspace.system.surfaces))
            push!(wakes,deepcopy(workspace.system.wakes))
            push!(rows,copy(workspace.iwake))
            push!(times,time)
        end
        solution = C.solve_chang_aeroelastic!(workspace.system,model.structural;
            time=model.parameters.t,time_steps=model.parameters.dt,
            freestream_history=workspace.fs_vec,wake,
            aerodynamic_load=(snapshot,state,step) -> C.aero_load_for_state!(
                model,workspace,snapshot,state,step),
            excitation=C.chang_excitation_options(model.config,model.parameters),
            integration=C.chang_integration_options(model.config,model.structural,model.parameters),
            animation=(; enabled=true,stride=3,record_frame=record))
        @test length(solution.animation_time_history) > 2
        @test length(solution.animation_surface_history) == length(solution.animation_time_history)
        @test last(solution.animation_time_history) == model.parameters.t[end]
    end
end

@info "Chang threaded wake tests completed" threads = Threads.nthreads()
end # module
