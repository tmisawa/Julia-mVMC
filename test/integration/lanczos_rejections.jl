@testset "First-step Lanczos rejection settings" begin
    M = MVMCOptimizers
    rank = "MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK"
    sample = "MVMC_LANCZOS_TEST_NONFINITE_SAMPLE"
    failures = "MVMC_LANCZOS_TEST_REBUILD_FAILURES"
    probe = (; data=(; modpara=(; lanczos_mode=1)), anti=false, backflow=nothing)
    for bad in ("-1", "1a", "0 ", "  ", "2.1", "9999999999999999999999999")
        for name in (rank, sample)
            withenv(name=>bad) do
                @test_throws ArgumentError M.lanczos_rejections(probe, M.serial_context())
            end
        end
        withenv(failures=>bad) do
            @test iszero(M.lanczos_rejections(probe, M.serial_context()).remaining)
        end
    end
    withenv(rank=>"1", sample=>" +2", failures=>"003") do
        @test_throws "parent communicator rank" M.lanczos_rejections(probe, M.serial_context())
        for r in 0:3
            control = M.lanczos_rejections(probe, (; rank0=r, size0=4, rank1=r%2))
            @test control.sample == (r == 1 ? 2 : -1)
            @test control.remaining == 3
        end
        @test M.lanczos_rejections(merge(probe, (; anti=true)), M.serial_context()) === nothing
    end
end

@testset "Exclude failed Lanczos samples for $name" for name in ("real", "fsz")
    mktempdir() do dir
        (; list, input, initial, mode) = prepare_backflow(dir, name, 1)
        file = joinpath(input, "modpara.def")
        text = replace(read(file, String), r"NLanczosMode +0"=>"NLanczosMode 1")
        function configure(samples, bins)
            write(file, replace(text, "NVMCSample 256"=>"NVMCSample $samples",
                                r"NDataQtySmp +1"=>"NDataQtySmp $bins"))
        end
        numbers(path, table, bin) =
            parse.(Float64, split(last(readlines(joinpath(path, "zvo_$(table)_00$bin.dat")))))
        function trial(out, samples, bins; sample=nothing, failures=nothing, rejected=false)
            configure(samples, bins)
            output_dir = joinpath(dir, out)
            dump = joinpath(dir, out*".dat")
            withenv("MVMC_LANCZOS_TEST_NONFINITE_SAMPLE"=>sample,
                    "MVMC_LANCZOS_TEST_REBUILD_FAILURES"=>failures,
                    "MVMC_LANCZOS_TEST_PROJECTION_BRANCH_AUDIT"=>"1",
                    "MVMC_BF_LANCZOS_STATE_CHECK"=>"1",
                    "MVMC_LANCZOS_ORACLE_DUMP"=>dump) do
                measure() = run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                if rejected
                    @test_throws "rejected 1/99 samples" measure()
                    @test !isfile(joinpath(output_dir, "zvo_ls_out_001.dat"))
                else
                    @test measure().status == 0
                    for bin in 1:bins
                        lost = failures !== nothing && bin > 1 ? 0 : 1
                        @test first(numbers(output_dir, "ls_support", bin)) == samples-lost
                    end
                end
                indices(file) = [parse(Int, split(line)[2]) for line in eachline(file)]
                kept = indices(dump)
                @test length(kept) == (failures !== nothing && bins > 1 ? samples : samples-1)
                if sample !== nothing
                    @test parse(Int, sample) ∉ kept
                end
                if name == "real"
                    lines = readlines(joinpath(output_dir, "sampler_drift_r0000.dat"))
                    action = sample === nothing ? "skip-lanczos-rebuild" : "skip-lanczos-nonfinite"
                    @test count(l -> endswith(l, action), lines) == 1
                    first_bin = sample === nothing ? "B 0 1 0" : "B 0 0 1"
                    @test first_bin in lines
                    bins == 1 || @test "B 1 0 0" in lines
                end
                if haskey(ENV, "MVMC_150_BIN")
                    if rejected
                        @test_throws ProcessFailedException run_mvmc_150(list; opt_para=initial)
                    else
                        run_mvmc_150(list; opt_para=initial)
                        for table in ("out", "ls_out", "ls_qqqq", "ls_support"), bin in 1:bins
                            ref = numbers(joinpath(input, "output"), table, bin)
                            @test numbers(output_dir, table, bin) ≈ ref atol=1e-9 rtol=0 nans=true
                        end
                    end
                    @test kept == indices(dump)
                end
            end
        end
        trial("threshold", 99, 1; sample="6", rejected=true)
        trial("boundary", 100, 1; sample="6")
        trial("retry", 128, 2; failures="1")
        # Actual overflow in H² must reach the same accounting as an
        # injected nonfinite vector. H itself is still finite.
        configure(32, 1)
        trans = joinpath(input, "trans.def")
        lines = readlines(trans)
        for i in 6:length(lines)
            fields = split(lines[i])
            isempty(fields) && continue
            lines[i] = join(vcat(fields[1:4], string.(parse.(Float64, fields[5:6]).*1e156)), " ")
        end
        write(trans, join(lines, "\n"), "\n")
        output_dir = joinpath(dir, "overflow")
        @test_throws "(>1%)" run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
        @test !isfile(joinpath(output_dir, "zvo_out_001.dat"))
        if haskey(ENV, "MVMC_150_BIN")
            @test_throws ProcessFailedException run_mvmc_150(list; opt_para=initial)
        end
    end
end
