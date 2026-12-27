# Run with mpiexec -n 2 julia -t1 --project=. test/mpi/mpi_lanczos2_smoke.jl
using MVMCOptimizers
using MPI
using Test

MPI.Init()
rank = MPI.Comm_rank(MPI.COMM_WORLD)
include(joinpath(@__DIR__, "..", "integration", "lanczos2_inputs.jl"))
try
    mktempdir() do dir
        root = joinpath(
            @__DIR__,
            "..",
            "integration",
            "reference",
            "hubbard_chain_real",
            "physcal_ref",
        )
        firststep = joinpath(dir, "firststep")
        cp(joinpath(root, "inputs"), firststep)
        para = joinpath(firststep, "modpara.def")
        write(para, replace(read(para, String), r"NSplitSize +1" => "NSplitSize 2"))
        result = run_phys_cal_from_namelist(
            joinpath(firststep, "namelist.def");
            mode = :real,
            opt_para = joinpath(root, "zqp_opt.dat"),
            output_dir = joinpath(dir, "step1"),
        )
        @test result.status == 0
        if rank == 0
            for file in
                ("zvo_ls_out_001.dat", "zvo_ls_qqqq_001.dat", "zvo_ls_cisajs_001.dat")
                actual = parse.(Float64, split(read(joinpath(dir, "step1", file), String)))
                expected =
                    parse.(Float64, split(read(joinpath(root, "expected", file), String)))
                @test actual ≈ expected atol=1e-8 rtol=1e-9
            end
        end
        # 18 pooled samples form nine blocks, but each ordinary chain
        # must independently admit a valid block partition.
        mktempdir(dir) do folder
            (; list, input, opt_para) = prepare_lanczos2(folder, "hubbard_projected"; samples=9)
            open(io->println(io, "NLanczosEstimatorMode 1"), joinpath(input, "modpara.def"), "a")
            output_dir=joinpath(folder, "native")
            @test_throws "NVMCSample must form" run_phys_cal_from_namelist(
                list; mode=:real, opt_para, output_dir,
            )
        end
        for group = 1:2
            folder=mktempdir(dir)
            (; list, input, opt_para)=prepare_lanczos2(folder, "hubbard_projected")
            para=joinpath(input, "modpara.def")
            write(
                para,
                replace(read(para, String), r"NSplitSize +1"=>"NSplitSize $group"),
                "NLanczosEstimatorMode 1\n",
            )
            output_dir=joinpath(folder, "native")
            @test run_phys_cal_from_namelist(list; mode = :real, opt_para, output_dir).status==0
            if rank==0
                lines=readlines(joinpath(output_dir, "zvo_pl_out_001.dat"))
                @test occursin(
                    "chains=$(2÷group) samples_per_chain=256 coefficient_samples=$(512÷group)",
                    lines[1],
                )
                vals=parse.(Float64, split(lines[3]))
                @test all(isfinite, vals)
                @test 0<vals[8]<=512÷group
                if group==2
                    oracle=joinpath(
                        @__DIR__,
                        "..",
                        "integration",
                        "reference",
                        "mvmc150",
                        "stabilized",
                        "hubbard_projected2.dat",
                    )
                    @test vals ≈ parse.(Float64, split(last(readlines(oracle)))) rtol=1e-9
                end
            end
        end
        for (n, group, name) in (
            (256, 1, "hubbard_chain_real"),
            (256, 2, "hubbard_projected"),
            (8, 1, "hubbard_chain_real"),
        )
            folder = mktempdir(dir)
            (; list, input, opt_para) = prepare_lanczos2(folder, name; samples = n)
            para = joinpath(input, "modpara.def")
            write(
                para,
                replace(read(para, String), r"NSplitSize +1" => "NSplitSize $group"),
            )
            output_dir = joinpath(folder, "native")
            solve() = run_phys_cal_from_namelist(list; mode = :real, opt_para, output_dir)
            if n == 256
                @test solve().status == 0
            else
                @test_throws ErrorException solve()
            end
            if rank == 0
                lines = readlines(joinpath(output_dir, "zvo_ls_support_001.dat"))
                @test parse(Int, first(split(last(lines)))) == 2n ÷ group
                @test occursin(
                    n == 256 ? "result=pass" : "result=inconclusive",
                    first(lines),
                )
                out = joinpath(output_dir, "zvo_ls2_out_001.dat")
                @test isfile(out) == (n == 256)
                if group == 2
                    oracle = joinpath(
                        @__DIR__,
                        "..",
                        "integration",
                        "reference",
                        "mvmc150",
                        "ls2",
                        "$(name)_ls2_out.dat",
                    )
                    values(path) = parse.(Float64, split(last(readlines(path))))
                    @test values(out) ≈ values(oracle) atol=1e-9
                end
            end
        end
    end
    println("Lanczos2 rank $rank passed")
catch err
    @error "Lanczos2 MPI failure" exception=(err, catch_backtrace())
    MPI.Abort(MPI.COMM_WORLD, 1)
    rethrow()
end
