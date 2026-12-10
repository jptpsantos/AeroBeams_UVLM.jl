using Test,DelimitedFiles

const EXAMPLE = normpath(joinpath(@__DIR__,".."))

# Run the script itself, with a small single-propeller case set in its parameters
function run_small_runner(directory)
    script = read(joinpath(EXAMPLE,"run_chang_linear_aeroelastic.jl"),String)
    for (name,value) in ("placement" => ":single","wingSpanwisePanels" => "4",
        "wingChordwisePanels" => "2","propellerRadialPanels" => "2",
        "propellerChordwisePanels" => "2","wakeWingChords" => "0.1",
        "wakePropellerRevolutions" => "0.05","endTime" => "0.001","plotResults" => "false",
        "animateWake" => "false","outputDirectory" => repr(directory))
        line = Regex("^$name = nothing","m")
        occursin(line,script) || error("run_chang_linear_aeroelastic.jl has no parameter $name")
        script = replace(script,line => "$name = $value")
    end
    sandbox = Module(:ChangRunner)
    Core.eval(sandbox,:(include(path) = Base.include($sandbox,path)))
    Base.include_string(sandbox,script,joinpath(EXAMPLE,"run_chang_linear_aeroelastic.jl"))
    return sandbox
end

@testset "Primary runner and dependency-free organized exports" begin
    mktempdir() do directory
        sandbox = run_small_runner(directory)
        run = Base.invokelatest(getproperty,sandbox,:problem)
        export_history = Base.invokelatest(getproperty,sandbox,:export_chang_organized_history)
        @test run.config.wake.maximum_rows_wing >= 1
        @test run.results.validation_passed
        single = Base.invokelatest(export_history,run)
        @test dirname(single.csv_path) == joinpath(directory,"multi_prop")
        data,headers = readdlm(single.csv_path,',',Float64; header=true)
        @test vec(headers) == string.(collect(keys(single.df)))
        @test data[:,1] == run.results.time
        @test data[:,4] == rad2deg.(run.results.propeller_pitch[1])
        @test isfile(single.txt_path)

        # Distinct synthetic histories make the inboard/outboard ordering observable.
        config = merge(run.config,(; propeller=merge(run.config.propeller,
            (; attachment_eta=[0.8,0.4]))))
        n = length(run.results.time)
        results = merge(
            run.results,
            (;
                propeller_pitch=[fill(0.1,n),fill(0.2,n)],
                propeller_yaw=[fill(0.3,n),fill(0.4,n)],
                propeller_attachment_node=[4,3],
                propeller_attachment_twist=[fill(0.01,n),fill(0.02,n)])
        )
        twin = Base.invokelatest(export_history,(; config,results))
        data,headers = readdlm(twin.csv_path,',',Float64; header=true)
        @test vec(headers) == string.(collect(keys(twin.df)))
        @test data[:,4] == fill(rad2deg(0.2),n)
        @test data[:,8] == fill(rad2deg(0.1),n)
        @test occursin("inboard_propeller_index = 2",read(twin.txt_path,String))
        @test occursin("outboard_propeller_index = 1",read(twin.txt_path,String))
        @test data[:,6] == fill(3,n)
        @test data[:,10] == fill(4,n)
        @test isfile(single.csv_path)
    end
end
