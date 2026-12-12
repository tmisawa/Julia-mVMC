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
        rank == 0 || return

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

MPI.Init()
try
    rank = MPI.Comm_rank(MPI.COMM_WORLD)
    @assert MPI.Comm_size(MPI.COMM_WORLD) == 4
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
