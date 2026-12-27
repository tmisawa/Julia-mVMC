# Run with mpiexec -n 2 julia -t1 --project=. test/mpi/mpi_lanczos2_smoke.jl
using MVMCOptimizers
using MPI
using Test

MPI.Init()
rank = MPI.Comm_rank(MPI.COMM_WORLD)
include(joinpath(@__DIR__, "..", "integration", "lanczos2_inputs.jl"))
include(joinpath(@__DIR__, "..", "integration", "backflow_inputs.jl"))

function check_lanczos_support_samples(rank)
    M = MVMCOptimizers
    ctx = M.build_parallel_context(1)
    data = (; modpara=(; nsite=1, lanczos_step=2))
    rows = ones(ComplexF64, 4, 3)
    state = (; phys_quantities=(; lanczos_samples=vec(rows)),
             electron_config=(; ele_num=ones(Int, 6)))
    rank == 1 && (rows[2, 2] = 1e155)
    mktempdir() do dir
        path = joinpath(dir, "oracle")
        for setting in (nothing, path)
            withenv("MVMC_LANCZOS_ORACLE_DUMP"=>setting) do
                msg = rank == 1 ? "support moment at sample 1" : "another rank"
                @test_throws msg M.dump_lanczos_oracle!(data, state, ctx, nothing)
            end
        end
        local_path = path * ".rank000$rank"
        @test length(readlines(local_path)) == (rank == 1 ? 1 : 3)
        rows[1, 2] = 0
        withenv("MVMC_LANCZOS_ORACLE_DUMP"=>path) do
            M.dump_lanczos_oracle!(data, state, ctx, nothing)
        end
        @test [split(row)[2] for row in readlines(local_path)] == ["0", "2"]
    end
end

function check_backflow_failures(rank)
    mktempdir() do dir
        (; list, initial, mode, input) = prepare_backflow(dir, "real", 1)
        para = joinpath(input, "modpara.def")
        text = replace(read(para, String), r"NVMCSample +\d+" => "NVMCSample 2")
        measure(dest) = run_phys_cal_from_namelist(
            list; mode, opt_para=initial, output_dir=joinpath(dir, dest),
        )
        # The output rank detects the support failure. Both chains must
        # stop before the second bin and retain the first bin's drift log.
        write(para, replace(text, r"NLanczosMode +0" => "NLanczosMode 1",
                            r"NDataQtySmp +1" => "NDataQtySmp 2"))
        drift = "sampler_drift_r000$(rank).dat"
        withenv("MVMC_SAMPLER_DRIFT_LOG" => "1") do
            msg = rank == 0 ? "Power-Lanczos support" : "Canonical output failed on another rank"
            @test_throws msg measure("support")
            rows = readlines(joinpath(dir, "support", drift))
            @test count(s -> !startswith(s, "#"), rows) == 4
            @test "B 0 0 0" in rows
            @test !any(startswith("F "), rows)

            # A write error on rank one must also stop the output rank.
            write(para, text)
            rank == 1 && mkpath(joinpath(dir, "badpath", drift))
            msg = rank == 1 ? drift : "Canonical bin finalization failed on another rank"
            @test_throws msg measure("badpath")
        end

        # Only the chain leader initializes the state. A zero pairing
        # matrix must fail before the other rank waits for its histogram.
        split_input = replace(text, r"NSplitSize +1" => "NSplitSize 2")
        write(para, split_input)
        saved = read(initial, String)
        write(initial, join(fill("0", length(split(saved))), " ") * "\n")
        msg = rank == 0 ? "initialize canonical sampler" : "Canonical sampling failed on another rank"
        @test_throws msg measure("zero")
        write(para, replace(split_input, r"NVMCCalMode +1" => "NVMCCalMode 0"))
        @test_throws msg run_para_opt_from_namelist(
            list; mode, nsteps=1, initial_def=initial, output_dir=joinpath(dir, "zero-opt"),
        )
        write(para, split_input)
        write(initial, saved)
        @test measure("recovered").status == 0
    end
end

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
    check_lanczos_support_samples(rank)
    check_backflow_failures(rank)
    println("Lanczos2 rank $rank passed")
catch err
    @error "Lanczos2 MPI failure" exception=(err, catch_backtrace())
    MPI.Abort(MPI.COMM_WORLD, 1)
    rethrow()
end
