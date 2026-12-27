@testset "BackFlow N-body dispatch and contractions" begin
    anti = "MVMC_BF_NBODY_DISPATCH_DUMP"
    fsz = "MVMC_BF_FSZ_NBODY_DISPATCH_DUMP"
    check = "MVMC_BF_NBODY_STATE_CHECK"
    read_fields(path) = Dict(k => parse(Float64, v) for (k, v) in split.(readlines(path)))
    for name in ("cmp", "real", "fsz")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            text = replace(read(params, String), "NVMCSample 256" => "NVMCSample 4")
            general = name == "fsz"
            write(params, general ? text : replace(text, r"Ncond +6" => "Ncond 4"))
            function solve()
                run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir=joinpath(dir, "phys"))
            end
            path = joinpath(dir, "dispatch.dat")
            unused = joinpath(dir, "other.dat")
            for enabled in (false, true)
                withenv(anti => general ? unused : path, fsz => general ? path : unused,
                        check => string(Int(enabled))) do
                    @test solve().status == 0
                end
                @test !isfile(unused)
                report = read_fields(path)
                @test report["scalar"] == report[general ? "physical_zero" : "zero"] == 1
                @test report["alias_rejections"] == 1
                @test report["stale_base_rejections"] == (enabled ? 3 : 0)
                @test report["state_checks"] == (enabled ? (general ? 634 : 18) : 0)
                @test report["max_direct_diff"] <= 1e-11
                @test all(iszero(v) for (k,v) in report if endswith(k,"_failures") || endswith(k,"_changed"))
                if general
                    @test report["contraction1"] == 1
                    @test report["rebuild3"] == 120
                    @test report["rebuild4"] == 24
                    @test report["max_imag"] > 1e-12
                else
                    @test report["dispatch1"] == 3
                    @test report["rebuild2"] == 2
                    @test report["full_rebuild"] == 5
                    @test report["max_n4_abs"] > 1e-12
                end
                if haskey(ENV, "MVMC_150_BIN")
                    ref = joinpath(dir, "reference.dat")
                    withenv((general ? fsz : anti) => ref, check => string(Int(enabled))) do
                        run_mvmc_150(list; opt_para=initial)
                    end
                    expected = read_fields(ref)
                    @test keys(expected) == keys(report)
                    @test all(k -> isapprox(report[k], expected[k]; atol=1e-10), keys(report))
                end
            end
            if !general
                # Three occupied and three vacant orbitals per spin do
                # not meet the four-particle diagnostic's setup contract.
                write(params, text)
                withenv(anti => path) do
                    @test_throws "dispatch check failed" solve()
                end
                report = read_fields(path)
                @test report["setup_failures"] == 1
                @test report["dispatch1"] == report["state_checks"] == 0
            end
        end
    end
end
