using Test
using MVMCOptimizers
using MVMCExpertModeParsers

@testset "Grand canonical weights include the sampling amplitude" begin
    weight = MVMCOptimizers.gc_reweight
    @test weight((3im, log(2.0)), log(3.0)) ≈ 4.0
    @test weight((2.0, 0.0), log(4.0)) ≈ 0.25
    @test_throws ErrorException weight((0im, 0.0), 0.0)
    @test_throws ErrorException weight((1.0, 0.0), -Inf)
end

@testset "mVMC 1.5.0 grand canonical measurements" begin
    root = joinpath(@__DIR__, "reference", "mvmc150", "gc")
    for name in
        ("AntiParallel", "MomentumProjection", "APBC_chain", "SpinProjection", "S1", "S2")
        @testset "$name, reweight=$rw" for rw in (0, 1)
            mktempdir() do dir
                input = joinpath(dir, "inputs")
                cp(joinpath(root, name, "inputs"), input)
                list = joinpath(input, "namelist.def")
                # At G=1 there is no spin projection. Compare a nonzero
                # NSPStot to the same six reference files generated at S=0.
                if name == "MomentumProjection" && rw == 1
                    params = joinpath(input, "modpara.def")
                    write(params, replace(read(params, String), r"NSPStot +0" => "NSPStot 1"))
                    @test MVMCExpertModeParsers.parse_expert_mode_files(list).modpara.nsp_stot == 1
                end
                open(io -> println(io, "\nreweight $rw"), joinpath(input, "modpara.def"), "a")
                opt_para = joinpath(input, "initial.def")
                mode = name == "APBC_chain" ? :fsz : :cmp
                output_dir = joinpath(dir, "julia")
                run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                external = haskey(ENV, "MVMC_150_BIN")
                external && run_mvmc_150(list; opt_para)
                numbers(path) = parse.(Float64, split(read(path, String)))
                for path in readdir(joinpath(root, name, "expected"); join = true)
                    file = basename(path)
                    expected = numbers(path)
                    @test numbers(joinpath(output_dir, file)) ≈ expected atol=1e-9 rtol=0
                    if external
                        out = file == "zvo_gc.dat" ? input : joinpath(input, "output")
                        @test numbers(joinpath(out, file)) ≈ expected atol=1e-9 rtol=0
                    end
                end
                parse_data() = MVMCExpertModeParsers.parse_expert_mode_files(list)
                params = joinpath(input, "modpara.def")
                original = read(params, String)
                if name == "MomentumProjection" && rw == 0
                    for line in ("Nsite 23171", "NSPGaussLeg 165191050", "NSPGaussLeg 0")
                        write(params, original * line * "\n")
                        @test_throws ErrorException parse_data()
                        if external
                            @test_throws ProcessFailedException run_mvmc_150(list; opt_para)
                        end
                    end
                end
                for line in ("NGCInitNelec 11", "NExUpdatePath 1", "2Sz 2", "NSRCG 1")
                    write(params, original*line*"\n")
                    @test_throws ErrorException parse_data()
                end
                write(params, original)
                if mode == :cmp
                    file = joinpath(input, "anomalousg.def")
                    valid = read(file, String)
                    for row in
                        ("1 0 0 0 0", "2 0 0 0 1", "1 5 0 0 1", "1 0 2 0 1", "1 0 0 0")
                        lines = readlines(file)
                        lines[end] = row
                        write(file, join(lines, "\n")*"\n")
                        @test_throws ErrorException parse_data()
                    end
                    write(file, valid)
                    write(params, original*"NGrandCanonical 0\n")
                    @test_throws ErrorException parse_data()
                end
            end
        end
    end
end

@testset "mVMC 1.5.0 grand canonical SR" begin
    for (name, mode) in (("S1", :cmp), ("APBC_chain", :fsz)), rw in (0, 1)
        root = joinpath(@__DIR__, "reference", "mvmc150", "gc", name)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(root, "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"NVMCCalMode +1"=>"NVMCCalMode 0",
                    r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
                    r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
                    r"DSROptStepDt +[^\n]+"=>"DSROptStepDt 0.002",
                ),
            )
            open(io -> println(io, "\nreweight $rw"), params, "a")
            if name=="S1"
                write(
                    list,
                    replace(
                        read(list, String),
                        r"(?m)^(AnomalousG|NBodyG|OneBodyG|TwoBodyG).+\n"=>"",
                    ),
                )
            end
            initial_def = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "julia")
            run_para_opt_from_namelist(list; mode, initial_def, output_dir, nsteps = 3)
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial_def)
            numbers(path) = parse.(Float64, split(read(path, String)))
            for (julia, c) in (
                ("zvo_out.dat", "zvo_out_001.dat"),
                ("zvo_var.dat", "zvo_var_001.dat"),
                ("zqp_opt.dat", "zqp_opt.dat"),
                ("zvo_gc.dat", "zvo_gc.dat"),
            )
                expected = numbers(joinpath(root, "sr", c[5:end]))
                @test numbers(joinpath(output_dir, julia)) ≈ expected atol=1e-9 rtol=0
                if external
                    out = c=="zvo_gc.dat" ? input : joinpath(input, "output")
                    @test numbers(joinpath(out, c)) ≈ expected atol=1e-9 rtol=0
                end
            end
        end
    end
end
