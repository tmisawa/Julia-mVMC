using Test, MVMCOptimizers

@testset "C 1.5.0 binary parameter records" begin
    for mode in (:real, :cmp), cal in 0:1
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs"), input)
            list = joinpath(input, "namelist.def")
            initial = joinpath(input, "initial.def")
            para = joinpath(input, "modpara.def")
            write(para, replace(read(para, String),
                r"NVMCCalMode +\d+" => "NVMCCalMode $cal",
                r"NDataIdxStart +\d+" => "NDataIdxStart 7",
                r"NDataQtySmp +\d+" => "NDataQtySmp 2",
                r"NSROptItrStep +\d+" => "NSROptItrStep 3",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                r"NVMCSample +\d+" => "NVMCSample 256"))
            for binary_output in (false, true)
                output_dir = joinpath(dir, string(binary_output))
                if cal == 0
                    run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial,
                                               output_dir, binary_output)
                else
                    run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir, binary_output)
                end
            end
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para=initial, binary_output=true)
            for i in 7:(7+cal)
                suffix = cal == 0 ? "" : "_00$i"
                name = "zvo_varbin_00$i.dat"
                rows = readlines(joinpath(dir, "false", "zvo_var$suffix.dat"))
                expected = map(rows) do row
                    fields = parse.(Float64, split(row))
                    complex.(fields[7:3:end], fields[8:3:end])
                end
                function records(path)
                    open(path) do io
                        @test read(io, Cint) == length(first(expected))
                        @test read(io, Cint) == (cal == 0 ? 3 : 1)
                        values = read!(io, similar(reduce(vcat, expected)))
                        @test eof(io)
                        values
                    end
                end
                actual = records(joinpath(dir, "true", name))
                @test actual == reduce(vcat, expected)
                if external
                    @test records(joinpath(input, "output", name)) ≈ actual atol=1e-8 rtol=0
                end
            end
        end
    end
end
