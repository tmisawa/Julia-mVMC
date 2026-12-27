function bf_dump_blocks(path)
    return [
        Dict(first(fields) => parse.(Float64, fields[2:end])
             for fields in split.(split(text, '\n')))
        for text in split(strip(read(path, String)), "\n\n")
    ]
end

@testset "BackFlow identity, Slater and finite-difference dumps" begin
    M = MVMCOptimizers
    for (name, cal) in (("real", 1), ("cmp", 0), ("mom", 1), ("fsz", 1))
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, cal)
            path = joinpath(input, "modpara.def")
            write(path, replace(read(path, String),
                                "NVMCSample 256" => "NVMCSample 8",
                                r"NDataQtySmp +1" => "NDataQtySmp 2"))
            function solve(output_dir)
                if cal == 1
                    run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
                else
                    run_para_opt_from_namelist(list; mode, nsteps = 3, initial_def = initial, output_dir)
                end
            end
            names = ("IDENTITY", "DIFF", "FD")
            function settings(prefix)
                return ["MVMC_BF_$(k)_DUMP" => (prefix === nothing ? nothing :
                        joinpath(dir, prefix*k)) for k in names]
            end
            withenv(settings(nothing)...) do
                @test solve(joinpath(dir, "plain")).status == 0
            end
            withenv(settings("jl")...) do
                @test solve(joinpath(dir, "on")).status == 0
            end
            # Central differences must leave the live sampler and optimizer alone.
            for file in (cal == 1 ? ["zvo_out_001.dat", "zvo_out_002.dat"] :
                                    ["zvo_out.dat", "zvo_var.dat"])
                @test read(joinpath(dir, "plain", file)) == read(joinpath(dir, "on", file))
            end
            if name == "fsz"
                @test all(k -> !ispath(joinpath(dir, "jl"*k)), names)
                return
            end
            identity, diff, fd = [bf_dump_blocks(joinpath(dir, "jl"*k)) for k in names]
            @test length(identity) == 1
            @test length(diff) == length(fd) == 8
            @test only(identity)["nan_count"] == [0]
            @test only(identity)["nqp_full"] == [name == "mom" ? 2 : 1]
            for (i, (a, b)) in enumerate(zip(diff, fd))
                @test a["sample"] == b["sample"] == [i-1]
                @test a["info_bf"] == b["info_base"] == b["fd_fail_count"] == b["nan_count"] == [0]
                @test a["e_bf"] ≈ b["energy_base"]
                @test a["max_abs_slater_diff_o"] == a["max_abs_main_order_slater_diff_o"]
                @test b["ap_flag"] == [1]
                @test b["step"] == [1e-6]
                @test only(b["max_abs_projbf_fd_diff"]) < 1e-6
                @test only(b["max_abs_orbital_fd_diff"]) < 1e-6
                @test only(b["nonzero_theta_count"]) == count(!iszero, b["ele_projbf_cnt"])
                @test length(b["ele_projbf_cnt"]) == 16only(b["nsite"])*only(b["nrange"])
                @test length(b["slater_elm_0_0"]) == 2only(b["nsite2"])
                @test length(b["spgl_0"]) == 6
                @test only(b["negative_qptrans_sign_count"]) ==
                      sum(count(<(0), b["qp_sign_$q"]) for q in 0:(Int(only(b["nmptrans"]))-1))
                re, im, dre, dim = b["projbf_derivative_0"]
                @test (dre, dim) == (name == "mom" ? (0, 0) : (-im, re))
            end
            if haskey(ENV, "MVMC_150_BIN")
                withenv(settings("c")...) do
                    run_mvmc_150(list; opt_para = initial)
                end
                ref = bf_dump_blocks(joinpath(dir, "cFD"))
                @test length(ref) == length(fd)
                for (actual, expected) in zip(fd, ref)
                    @test keys(actual) == keys(expected)
                    # The location of the largest roundoff error can vary.
                    for (k, row) in expected
                        (startswith(k, "max_") || endswith(k, "_at_max")) && continue
                        @test actual[k] ≈ row atol=1e-8 rtol=1e-8
                    end
                end
            end
        end
    end
end
