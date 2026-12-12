# mpiexec -n 4 julia -t1 --project=. test/mpi/mpi_direct_sr_150.jl
# Two chains, each with two ranks. Five samples gives an uneven partition,
# and a single sample leaves one rank with no local O columns.
using MPI
using MVMCOptimizers
using Test

function compare_split_sr(model, mode, samples, rank)
    mktempdir() do dir
        fixture = "$(model)_chain_$(mode)"
        source = joinpath(@__DIR__, "..", "integration", "reference", fixture, "inputs")
        input = joinpath(dir, "inputs")
        cp(source, input)
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        for (key, value) in (("NSplitSize", 2), ("NStore", 1), ("NSRCG", 0),
                             ("NSROptItrStep", 2), ("NSROptItrSmp", 1),
                             ("NVMCWarmUp", 3), ("NVMCSample", samples))
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text)
        output_dir = joinpath(dir, "native")
        result = run_para_opt_from_namelist(joinpath(input, "namelist.def");
            nsteps=2, mode, output_dir)
        @test result.status == 0
        @test length(result.zvo_first_n) == (rank == 0 ? 2 : 0)
        srinfo = joinpath(output_dir, "zvo_SRinfo.dat")
        @test isfile(srinfo) == (rank == 0)
        rank == 0 || return
        rows = readlines(srinfo)
        @test length(rows) == 3
        @test all(row -> length(split(row)) == 8, rows)

        numbers(path) = parse.(Float64, split(read(path, String)))
        for (table, file) in (("out", "zvo_out.dat"), ("var", "zvo_var.dat"), ("opt", "zqp_opt.dat"))
            ref = joinpath(@__DIR__, "reference", "mvmc150", "$(model)_$(samples)_$(mode)_$table.dat")
            actual = numbers(joinpath(output_dir, file))
            expected = numbers(ref)
            @test length(actual) == length(expected)
            @test maximum(abs, actual - expected) <= 1e-8
        end
    end
end

# C mVMC v1.5.0 (fbe4d1da), four ranks, three translations. One rank
# receives no QP, but all ranks must follow the same Markov chain.
function compare_split_fsz(real_mode, rank)
    mktempdir() do dir
        source = joinpath(@__DIR__, "..", "integration", "reference", "hubbard_chain_fsz", "inputs")
        input = joinpath(dir, "inputs")
        cp(source, input)
        list = joinpath(input, "namelist.def")
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        for (key, value) in (("NMPTrans", 3), ("NSplitSize", 4), ("NStore", Int(real_mode)),
                             ("NExUpdatePath", 1), ("NSROptItrStep", 2), ("NSROptItrSmp", 1),
                             ("NVMCWarmUp", 4), ("NVMCSample", 24))
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text)
        for name in ("orbitalidx.def", "orbitalidxpara.def")
            path = joinpath(input, name)
            write(path, replace(read(path, String), r"(?m)^ComplexType\s+\d+" =>
                                "ComplexType $(Int(!real_mode))"))
        end
        open(joinpath(input, "qptransidx.def"), "w") do io
            println(io, "====\nNQPTrans 3\n====\n====\n====\n0 0.6\n1 0.3\n2 0.1")
            for q in 0:2, site in 0:5
                println(io, "$q $site $(mod(site+q, 6)) 1")
            end
        end
        output_dir = joinpath(dir, "out")
        opt = run_para_opt_from_namelist(list; nsteps=2, mode=:fsz, initial_def=:none, output_dir)
        @test opt.status == 0
        expected = real_mode ?
            [7.040761630250678, 6.032317614338191, 4.833279674586597] :
            [7.630937608520135, 5.156601571523357, 8.443269224750447]
        initial = joinpath(output_dir, "zqp_opt.dat")
        checkpoint = MPI.bcast(rank == 0 ? read(initial) : nothing, 0, MPI.COMM_WORLD)
        if rank == 0
            energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
            @test energies ≈ expected[1:2] atol=1e-8
        else
            write(initial, checkpoint)
        end
        write(para, replace(text, r"(?m)^NVMCCalMode\s+0" => "NVMCCalMode 1"))
        phys = run_phys_cal_from_namelist(list; opt_para=initial, mode=:fsz, output_dir)
        @test phys.status == 0
        if rank == 0
            values = parse.(Float64, split(read(joinpath(output_dir, "zvo_out_001.dat"), String)))
            @test values[1] ≈ expected[3] atol=1e-8
            @test values[2] ≈ (real_mode ? 0.0 : -0.28154988573915785) atol=1e-8
        end
    end
end

MPI.Init()
try
    rank = MPI.Comm_rank(MPI.COMM_WORLD)
    @assert MPI.Comm_size(MPI.COMM_WORLD) == 4
    @testset "FSZ split with an empty projection slice" begin
        compare_split_fsz(true, rank)
        compare_split_fsz(false, rank)
    end
    @testset "C mVMC 1.5.0 direct SR with NSplitSize=2 and NStore=1" begin
        for (model, mode, samples) in (("hubbard", :real, 5), ("hubbard", :cmp, 5),
                                       ("heisenberg", :fsz, 5), ("hubbard", :cmp, 1))
            compare_split_sr(model, mode, samples, rank)
        end
    end
catch err
    @error "MPI direct SR comparison failed" exception=(err, catch_backtrace())
    MPI.Abort(MPI.COMM_WORLD, 1)
    rethrow()
end
