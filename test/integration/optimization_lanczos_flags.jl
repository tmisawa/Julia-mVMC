@testset "SR accepts first-step measurement selectors in spin-conserving inputs" begin
    for mode in (:real, :cmp)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs"), input)
            list = joinpath(input, "namelist.def")
            initial = joinpath(input, "initial.def")
            params = joinpath(input, "modpara.def")
            text = replace(read(params, String),
                r"NSROptItrStep +\d+" => "NSROptItrStep 3",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                r"NVMCSample +\d+" => "NVMCSample 64")
            for selector in 0:2
                write(params, replace(text, r"NLanczosMode +0" => "NLanczosMode $selector"))
                output_dir = joinpath(dir, "sr$selector")
                result = run_para_opt_from_namelist(list; mode, nsteps=3,
                    initial_def=initial, output_dir)
                @test result.status == 0
                @test length(result.zvo_first_n) == 3
                @test !any(occursin(r"(?i)lanczos|qqqq", file) for file in readdir(output_dir))
                for file in ("zvo_out.dat", "zvo_var.dat", "zvo_SRinfo.dat", "zqp_opt.dat")
                    @test read(joinpath(output_dir, file)) == read(joinpath(dir, "sr0", file))
                end
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    values(path) = parse.(Float64, split(read(path, String)))
                    @test values(joinpath(output_dir, "zvo_out.dat")) ≈
                          values(joinpath(input, "output", "zvo_out_001.dat")) atol=1e-8
                end
            end
        end
    end
end
