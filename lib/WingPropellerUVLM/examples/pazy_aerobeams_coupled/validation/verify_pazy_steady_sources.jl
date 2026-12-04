# Execute the numerical sections of the actual dev/Pazy scripts, substituting
# only the paired CSV speed grid. Do not compare against a copied implementation.
if !isdefined(@__MODULE__,:run_s0_steady_pitch_range)
    include(joinpath(@__DIR__,"..","run_pazy_s0_steady_pitch_range.jl"))
end
if !isdefined(@__MODULE__,:run_pazy_swept_steady_pitch_range)
    include(joinpath(@__DIR__,"..","run_pazy_swept_steady_pitch_range.jl"))
end
using Test
using SHA
LinearAlgebra.BLAS.set_num_threads(1)

function interpolate_pazy_response(x,y,target)
    i = clamp(searchsortedlast(x,target),1,length(x)-1)
    return y[i] + (y[i+1] - y[i]) * (target - x[i]) / (x[i+1] - x[i])
end

function verify_pazy_steady_sources(; outputDirectory=joinpath(@__DIR__,"..","output","steady_source_comparison"))
    mkpath(outputDirectory)
    sourceRows = Vector{Any}[]
    metricRows = Vector{Any}[]
    experimentalRows = Vector{Any}[]
    provenance = String[]
    @testset "Paired native results match dev/Pazy" begin
        for sweep in (0,10,20)
            directory = sweep == 0 ? S0_STUDY_DIRECTORY : SWEPT_STUDY_DIRECTORY
            values = first(readdlm(joinpath(directory,"steady_pitch_range.csv"),',',Float64; header=true))
            sweep == 0 || (values = values[isapprox.(values[:,1],sweep; atol=1e-8),:])
            pitchColumn,speedColumn = sweep == 0 ? (1,2) : (2,3)
            speeds = sort(unique(values[:,speedColumn]))
            expectedSpeeds = sweep == 0 ? S0_BEAM_ROD_AIRSPEEDS : SWEPT_AIRSPEEDS
            expectedPitches = sweep == 0 ? S0_PITCH_RANGE : SWEPT_PITCH_RANGE
            @test speeds == expectedSpeeds
            @test size(values,1) == length(expectedSpeeds) * length(expectedPitches)
            relative = sweep == 0 ? "dev/Pazy/S0/S0PitchRange.jl" :
                "dev/Pazy/S$sweep/S$(sweep)SteadyPitchRange.jl"
            path = joinpath(REPOSITORY_ROOT,relative)
            source = read(path,String)
            push!(provenance,"$relative SHA256=$(bytes2hex(sha256(source)))")
            numerical = first(split(source,"# Load"; limit=2))
            numerical = replace(numerical,r"(?m)^URange = .*" => "URange = $(repr(speeds))")
            scope = Module(gensym(:PazySource))
            Base.include_string(scope,numerical,path)
            sourcePitches = rad2deg.(Base.invokelatest(getfield,scope,:θRange))
            sourceOOP = Base.invokelatest(getfield,scope,sweep == 0 ? :tip_OOP : :tipOOP) .* (100 / Base.invokelatest(getfield,scope,:L))
            sourceAngle = Base.invokelatest(getfield,scope,sweep == 0 ? :tip_twist : :tipAoA)
            sourceStrain = sweep == 0 ? nothing : 1e6 .* Base.invokelatest(getfield,scope,:epsSG)
            nativeColumns = sweep == 0 ? (5,6) : (6,19,21)
            uvlmColumns = sweep == 0 ? (7,8) : (8,20,22)
            quantities = sweep == 0 ? ("oop_pct","twist_deg") : ("oop_pct","te_strain_ue","tip_aoa_deg")
            sourceArrays = sweep == 0 ? (sourceOOP,sourceAngle) : (sourceOOP,sourceStrain,sourceAngle)
            convergedColumn = sweep == 0 ? 9 : 10
            @test all(values[:,convergedColumn] .== 1)
            for row in eachrow(values)
                i = findfirst(p -> isapprox(p,row[pitchColumn]; atol=1e-8),sourcePitches)
                j = findfirst(==(row[speedColumn]),speeds)
                for (quantity,column,reference) in zip(quantities,nativeColumns,sourceArrays)
                    expected = reference[i,j]
                    error = row[column] - expected
                    push!(sourceRows,Any[sweep,row[pitchColumn],row[speedColumn],quantity,expected,row[column],error])
                    @test isapprox(row[column],expected; atol=1e-5,rtol=1e-7)
                end
            end
            for pitch in unique(values[:,pitchColumn])
                branch = values[values[:,pitchColumn] .== pitch,:]
                for (response,(quantity,nativeColumn,uvlmColumn)) in enumerate(zip(quantities,nativeColumns,uvlmColumns))
                    errors = branch[:,uvlmColumn] - branch[:,nativeColumn]
                    push!(metricRows,Any[sweep,pitch,quantity,length(errors),
                        sqrt(sum(abs2,errors) / length(errors)),maximum(abs,errors),sum(errors) / length(errors)])
                    sweep == 0 && response == 2 && pitch == 3 && continue
                    experimental = if sweep == 0
                        filename = response == 1 ? "tip_u3Vsq_rootPitch$(Int(pitch))_ExpTest1.txt" :
                            "tip_thetaVsU_rootPitch$(Int(pitch))_Exp.txt"
                        data = readdlm(joinpath(REPOSITORY_ROOT,"test","referenceData","Pazy",filename))
                        response == 1 && (data[2,:] .*= 100 / Base.invokelatest(getfield,scope,:L))
                        data
                    else
                        swept_experimental_data(sweep,Int(pitch),response)
                    end
                    x = branch[:,sweep == 0 && response == 1 ? 3 : speedColumn]
                    indices = findall(v -> first(x) <= v <= last(x),experimental[1,:])
                    for (method,column) in (("native",nativeColumn),("uvlm",uvlmColumn))
                        differences = [interpolate_pazy_response(x,branch[:,column],experimental[1,k]) -
                            experimental[2,k] for k in indices]
                        isempty(differences) && continue
                        push!(experimentalRows,Any[sweep,pitch,quantity,method,length(differences),
                            sqrt(sum(abs2,differences) / length(differences)),
                            maximum(abs,differences),sum(differences) / length(differences)])
                    end
                end
            end
        end
    end
    for (file,columns,rows) in (
        ("native_source_differences.csv",["sweep_deg","pitch_deg","airspeed_m_s","quantity","dev_source","native_benchmark","difference"],sourceRows),
        ("uvlm_native_errors.csv",["sweep_deg","pitch_deg","quantity","count","rmse","max_abs_error","mean_error"],metricRows),
        ("experimental_errors.csv",["sweep_deg","pitch_deg","quantity","method","count","rmse","max_abs_error","mean_error"],experimentalRows))
        open(joinpath(outputDirectory,file),"w") do io
            writedlm(io,permutedims(columns),',')
            for row in rows
                writedlm(io,permutedims(row),',')
            end
        end
    end
    for relative in ("src/SampleModels.jl","src/Airfoil.jl",
        "test/referenceData/sweptPazy/tipLossFunction_VLM_tan_fixed.csv",
        "test/referenceData/sweptPazyS10/static_results.jld2",
        "test/referenceData/sweptPazyS20/static_results.jld2")
        push!(provenance,"$relative SHA256=$(bytes2hex(sha256(read(joinpath(REPOSITORY_ROOT,relative)))))")
    end
    write(joinpath(outputDirectory,"source_provenance.txt"),join(provenance,"\n") * "\n")
    open(joinpath(outputDirectory,"comparison_summary.txt"),"w") do io
        println(io,"Updated Pazy static sweeps: 183 S0 + 426 S10 + 426 S20 conditions.")
        println(io,"All native/source checks and UVLM convergence flags passed.")
        println(io,"Models: refined mesh, explicit 16-element rods, native NACA0018Pazy / VLM_tan_fixed.")
        println(io,"S0: Test 1 balance mass. S10/S20: TE configuration. S20 pitch offset: +0.5 deg.")
        println(io,"UVLM: symmetric 4 x 15 grid, 40 wake rows; original convergence tolerances.")
        println(io,"S0 uses U=0.001 m/s in place of zero; the source check uses that same speed.")
        println(io,"OOP errors are percentage points of semispan; strains are microstrain; angles are degrees.")
        println(io,"Experimental comparisons interpolate each curve at measurement speeds (S0 OOP: dynamic pressure); no extrapolation.")
        println(io,"Native tip AoA is the last structural element's effective angle; UVLM uses the geometric tip chord-normal plane.")
        for sweep in (0,10,20)
            println(io,"\nS$sweep:")
            quantities = unique(row[4] for row in sourceRows if row[1] == sweep)
            for quantity in quantities
                rows = filter(row -> row[1] == sweep && row[4] == quantity,sourceRows)
                maxDifference = maximum(abs(row[7]) for row in rows)
                metrics = filter(row -> row[1] == sweep && row[3] == quantity,metricRows)
                rmse = sqrt(sum(row[4] * row[5]^2 for row in metrics) / sum(row[4] for row in metrics))
                maxError = maximum(row[6] for row in metrics)
                println(io,"  $quantity: maximum native/source difference=$maxDifference; UVLM/native RMSE=$rmse; max absolute error=$maxError")
            end
        end
    end
    println("Source comparison written to ",outputDirectory)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && verify_pazy_steady_sources()
