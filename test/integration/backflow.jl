using Test
using MVMCOptimizers
using MVMCExpertModeParsers

include("backflow_inputs.jl")

@testset "BackFlow signed bonds, compact groups and SR" begin
    for name in ("real", "cmp", "mom", "fsz", "fixed"), cal in (0, 1)
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, name, cal)
            output_dir=joinpath(dir, "julia")
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            if cal==1
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
                tables=("out", "cisajs", "cisajscktalt")
            else
                run_para_opt_from_namelist(
                    list;
                    mode,
                    nsteps = 3,
                    initial_def = initial,
                    output_dir,
                )
                tables=("out", "var", "opt")
            end
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in tables
                ref=numbers(joinpath(bf, "$name$(cal)_$table.dat"))
                c=table=="opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native=cal==1 ? c : replace(c, "_001"=>"")
                @test numbers(joinpath(output_dir, native)) ≈ ref atol=1e-9 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ ref atol=1e-9 rtol=0
                end
            end
        end
    end
    mktempdir() do dir
        (; input, list)=prepare_backflow(dir, "mom", 1)
        for (file, from, to) in (
            ("rangebf.def", "0 5 1 -1", "0 5 1 1"),
            ("rangebf.def", "0 0 0 1", "0 0 0 -1"),
            ("rangebf.def", "0 1 1 1", "0 1 1"),
            ("bf.def", "BFCompact 1", "BFCompact 2"),
            ("bf.def", "9 1", "8 1"),
        )
            path=joinpath(input, file)
            original=read(path, String)
            write(path, replace(original, from=>to))
            @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(list)
            write(path, original)
        end
    end
end

@testset "BackFlow Power-Lanczos" begin
    for name in ("real", "cmp", "fsz")
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, name, 1)
            output_dir=joinpath(dir, "julia")
            params=joinpath(input, "modpara.def")
            write(
                params,
                replace(read(params, String), r"NLanczosMode +0"=>"NLanczosMode 1"),
            )
            run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            numbers(path) = parse.(Float64, split(last(readlines(path))))
            for table in ("ls_out", "ls_qqqq", "ls_support")
                ref=numbers(joinpath(bf, "$(name)_$table.dat"))
                file="zvo_$(table)_001.dat"
                @test numbers(joinpath(output_dir, file)) ≈ ref atol=1e-9 rtol=0 nans=true
                if external
                    @test numbers(joinpath(input, "output", file)) ≈ ref atol=1e-9 rtol=0 nans=true
                end
            end
        end
    end
end

@testset "Spin-changing NBodyG and NBodyInterAll" begin
    for backflow in (false, true)
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
            if !backflow
                write(list, replace(read(list, String), r"(?m)^BF.*$" => ""))
                v = split(read(initial, String))
                write(initial, join(vcat(v[1:69], v[100:end]), " "), "\n")
            end
            open(list, "a") do io
                println(io, "NBodyG ng.def\nNBodyInterAll ni.def")
            end
            flip = "3 0 0 1 1 2 0 2 0 3 1 3 1"
            adj = "3 3 1 3 1 2 0 2 0 1 1 0 0"
            write(joinpath(input, "ng.def"),
                  "=====\nNNBodyG 4\n=====\n=====\n=====\n1 0 0 1 1\n2 0 0 1 1 1 1 0 0\n$flip\n$adj\n")
            write(joinpath(input, "ni.def"),
                  "=====\nNNBodyInterAll 2\n=====\n=====\n=====\n$flip 0.3 0.2\n$adj 0.3 -0.2\n")
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para=initial)
            output_dir = joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in ("out", "NBodyG")
                file = "zvo_$(table)_001.dat"
                oracle = joinpath(bf, "spinflip_$(backflow)_$table.dat")
                if external
                    @test numbers(joinpath(input, "output", file)) ≈ numbers(oracle) atol=1e-9 rtol=0
                end
                @test numbers(joinpath(output_dir, file)) ≈ numbers(oracle) atol=1e-9 rtol=0
            end
        end
    end
end
