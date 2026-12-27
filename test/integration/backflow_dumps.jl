function bf_dump_blocks(path)
    return [
        Dict(first(fields) => parse.(Float64, fields[2:end])
             for fields in split.(split(text, '\n')))
        for text in split(strip(read(path, String)), "\n\n")
    ]
end

@testset "BackFlow identity, Slater and finite-difference dumps" begin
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
                @test length(b["ele_projbf_cnt"]) == 16 * only(b["nsite"]) * only(b["nrange"])
                @test length(b["slater_elm_0_0"]) == 2 * only(b["nsite2"])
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

@testset "BackFlow Green diagnostics and state preservation" begin
    for name in ("real", "cmp", "mom")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            path = joinpath(input, "modpara.def")
            write(path, replace(read(path, String), "NVMCSample 256" => "NVMCSample 4"))
            # All two-hop products, including coincidences and Pauli zeros.
            # The spin of the first pair is fixed. Each spin has three particles.
            open(joinpath(input, "greentwo.def"), "w") do io
                println(io, "====\nNCisAjsCktAltDC 2592\n====\n====\n====")
                for i in 0:5, j in 0:5, k in 0:5, l in 0:5, s in 0:1
                    println(io, "$i 0 $j 0 $k $s $l $s")
                end
            end
            function paths(prefix)
                return ["MVMC_BF_GREEN$(k)_DUMP" => joinpath(dir, "$(prefix)green$k") for k in 1:2]
            end
            output_dir = joinpath(dir, "out")
            withenv(paths("jl")...) do
                @test run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir).status == 0
            end
            if haskey(ENV, "MVMC_150_BIN")
                withenv(paths("c")...) do
                    run_mvmc_150(list; opt_para = initial)
                end
            end
            for k in 1:2
                records = bf_dump_blocks(joinpath(dir, "jlgreen$k"))
                @test length(records) == 4
                for (sample, row) in enumerate(records)
                    @test row["sample"] == [sample-1]
                    @test row["all_complex_flag"] == [Int(name != "real")]
                    @test row["info_fail_count"] == row["nan_count"] == row["state_change_count"] == [0]
                    @test only(row["max_abs_green$(k)_diff"]) < 1e-9
                    @test only(row["max_abs_bruteforce"]) > 0
                    if k == 1
                        @test row["state_check_count"] == row["compared_count"] == [18]
                        @test row["skipped_count"] == [54]
                    else
                        @test row["n_twobodyg"] == [2592]
                        @test row["state_check_count"] == [6*5*4*3 + 30^2]
                        @test row["compared_count"] == [(3*2)^2 + 3^4]
                        @test row["skipped_count"] == [2592-117]
                    end
                end
                if haskey(ENV, "MVMC_150_BIN")
                    reference = bf_dump_blocks(joinpath(dir, "cgreen$k"))
                    @test length(reference) == length(records)
                    for (actual, expected) in zip(records, reference)
                        @test keys(actual) == keys(expected)
                        for (key, values) in expected
                            if endswith(key, "_count") || startswith(key, "max_abs_")
                                @test actual[key] ≈ values atol=1e-9 rtol=1e-9
                            end
                        end
                    end
                end
            end
        end
    end
end

@testset "General-orbital BackFlow SR derivative check" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        write(input, """
            model = HubbardGC
            lattice = chain
            L = 4
            t = 1
            nelec = 4
            ComplexType = 1
            NVMCCalMode = 1
            NMPTrans = 1
            NVMCSample = 4
            NDataQtySmp = 1
            """)
        list = MVMCExpertModeParsers.generate_standard_inputs(input; output_dir = dir)
        lines = filter(line -> !startswith(strip(line), "Orbital"), readlines(list))
        write(list, replace(join(lines, "\n"), "# OrbitalGeneral" => "OrbitalGeneral"),
              "\nBFRange range.def\nBF bf.def\n")
        ref = joinpath(@__DIR__, "reference", "mvmc150", "bf")
        cp(joinpath(ref, "compact.def"), joinpath(dir, "bf.def"))
        open(joinpath(dir, "range.def"), "w") do io
            for line in readlines(joinpath(ref, "rangebf.def"))[1:10]
                println(io, line)
            end
            for i in 0:3, offset in (0, -1, 1)
                println(io, i, " ", mod(i+offset, 4), " ", abs(offset), " 1")
            end
        end
        outputs = Vector{UInt8}[]
        for fixed in (nothing, "0")
            path = joinpath(dir, "sr.dat")
            output_dir = mktempdir(dir)
            withenv("MVMC_BF_FSZ_SR_DIFF_DUMP" => path,
                    "MVMC_BF_FSZ_SR_DIFF_FIXED_CONFIG" => fixed) do
                @test run_phys_cal_from_namelist(list; mode = :fsz, opt_para = nothing, output_dir).status == 0
                push!(outputs, read(joinpath(output_dir, "zvo_out_001.dat")))
                row = only(bf_dump_blocks(path))
                @test row["sample"] == [0]
                @test row["fixed_configuration"] == [Int(fixed !== nothing)]
                @test row["configuration"] == [0, 0, 1, 0, 1, 1, 3, 1]
                @test row["info_no_bf"] == row["info_bf"] == row["fd_fail_count"] == row["nan_count"] == [0]
                @test row["max_abs_caller_slater_restore_diff"] == [0]
                @test only(row["nonzero_theta_count"]) > 0
                for block in ("projbf", "orbital")
                    @test only(row["nonzero_$(block)_fd_count"]) > 0
                    @test only(row["max_abs_$(block)_fd_diff"]) < 1e-6
                end
                if haskey(ENV, "MVMC_150_BIN")
                    rm(path)
                    run_mvmc_150(list)
                    expected = only(bf_dump_blocks(path))
                    @test keys(row) == keys(expected)
                    for (key, values) in expected
                        (startswith(key, "max_") || endswith(key, "_at_max")) && continue
                        @test row[key] ≈ values atol=1e-9 rtol=1e-9
                    end
                end
            end
        end
        @test first(outputs) == last(outputs)
    end
end

@testset "Directed BackFlow coefficients and central-difference step" begin
    for text in ("0", "1e-400", "-1e-7", "0.0101", "Inf", "NaN", "7e-5x", "0.01 ")
        withenv("MVMC_BF_TEST_FD_STEP"=>text) do
            @test_throws ErrorException MVMCOptimizers.bf_fd_step()
        end
    end
    for (text, expected) in (("0.01", 0.01), ("", 1e-6))
        withenv("MVMC_BF_TEST_FD_STEP"=>text) do
            @test MVMCOptimizers.bf_fd_step() == expected
        end
    end
    for name in ("real", "mom")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 2"))
            dump = joinpath(dir, "coefficients")
            withenv("MVMC_BF_TEST_FD_STEP"=>"3e-6", "MVMC_BF_TEST_COEFFICIENT_DUMP"=>"1",
                    "MVMC_BF_FD_DUMP"=>dump) do
                run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir=dir)
            end
            blocks = bf_dump_blocks(dump)
            @test length(blocks) == 2
            for block in blocks
                @test block["step"] == [3e-6]
                @test block["fd_fail_count"] == [0]
                L = Int(only(block["nsite"]))
                nq = Int(only(block["nqpfull"]))
                ns = Int(only(block["nslater"]))
                @test count(startswith("coef_"), keys(block)) == 6nq*L^2
                row(k) = reinterpret(ComplexF64, block[k])
                orbital = [only(row("slater_param_$k")) for k in 0:ns-1]
                for q in 0:nq-1, i in 0:L-1, j in 0:L-1
                    for (tag, x, y, sign) in (("a", i, j+L, 1), ("b", i+L, j, -1))
                        suffix = "$(tag)_$(q)_$(i)_$j"
                        coef = row("coef_orbital_"*suffix)
                        value = row("slater_elm_$(q)_$x")[y+1]
                        @test sum(coef .* orbital) ≈ sign*value atol=1e-12
                        re = row("coef_proj_real_"*suffix)
                        im_part = row("coef_proj_imag_"*suffix)
                        @test iszero(im_part[1])
                        @test im_part[2:end] == im .* re[2:end]
                    end
                end
            end
        end
    end
end
