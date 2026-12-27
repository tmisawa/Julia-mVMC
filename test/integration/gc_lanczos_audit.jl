using Test
using MVMCOptimizers

@testset "Grand canonical Lanczos summary and fault controls" begin
    mktempdir() do dir
        root = joinpath(@__DIR__, "reference", "mvmc150", "gc")
        function measure(name, samples, fault; summary="1", label=fault)
            input = joinpath(dir, "inputs-"*label)
            cp(joinpath(root, name, "inputs"), input)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), r"NVMCSample +\d+"=>"NVMCSample $samples"))
            list = joinpath(input, "namelist.def")
            opt_para = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "output-"*label)
            log = joinpath(dir, "stdout-"*label)
            trace = fault == "bootstrap_numeric" ? "01" : "1"
            withenv("MVMC_GC_LANCZOS_TEST_SUMMARY"=>summary, "MVMC_GC_LANCZOS_TEST_FAULT"=>fault,
                    "MVMC_GC_B0_LANCZOS_TRACE"=>trace) do
                cd(input) do
                    open(log, "w") do io
                        redirect_stdout(io) do
                            run_phys_cal_from_namelist(list; mode=:cmp, opt_para, output_dir)
                        end
                    end
                end
            end
            return readlines(log)
        end

        # A nonempty value enables the summary, even "0". The first
        # bootstrap draw can be retried without changing the frozen basis.
        baseline = measure("PLFirstLanczos", 256, ""; summary="0", label="baseline")
        retried = measure("PLFirstLanczos", 256, "bootstrap_numeric")
        summary_line(log) = only(filter(startswith("GC_LANCZOS_SUMMARY v1 "), log))
        raw = summary_line(baseline)
        retry = summary_line(retried)
        @test endswith(raw, "chains=1 bootstrap=1:0:0:0:0 sectors=44,0,212,0,0")
        @test endswith(retry, "chains=1 bootstrap=2:0:1:0:0 sectors=38,0,218,0,0")
        @test first(split(raw, " bootstrap=")) == first(split(retry, " bootstrap="))
        fields = split(raw)
        values(k) = parse.(Float64, split(last(split(fields[k], '=')), ','))
        @test values(3) ≈ [1.0, 0.0] atol=1e-12
        @test values(4) ≈ [-0.5380044373317414, 0.0049694423241573955] atol=1e-12
        @test values(5) ≈ [-1.2624719743536867, 0.0] atol=1e-12

        path(label) = joinpath(dir, "inputs-"*label, "gc-b0-lanczos.chain0")
        @test !isfile(path("bootstrap_numeric"))
        records = readlines(path("baseline"))
        @test count(startswith("S "), records) == 3*256
        @test count(startswith("C "), records) == 3*8
        @test count(startswith("T "), records) == 8
        @test !any(startswith("F1 "), records)
        @test "C coefficient-sample 2 477 318 432 273" in records
        @test "C final-sample 0 40 29 24 13" in records
        @test "C final-sample 2 472 345 280 153" in records
        @test last(records) == "END 0"

        for (fault, reason) in (("unknown", "unknown MVMC_GC_LANCZOS_TEST_FAULT"),
                                ("bootstrap_exhausted", "stage=final-bootstrap chain=0 N=2"),
                                ("final_numeric", "stage=final-sample chain=0 N=2"))
            @test_throws reason measure("PLFirstLanczos", 256, fault)
            @test !occursin("GC_LANCZOS_SUMMARY", read(joinpath(dir, "stdout-"*fault), String))
            @test !isfile(joinpath(dir, "output-"*fault, "zvo_pl_out_001.dat"))
        end
        @test !isfile(path("unknown"))
        for fault in ("bootstrap_exhausted", "final_numeric")
            @test last(readlines(path(fault))) == "END 5"
        end
        @test occursin("attempts=1024 exact_zero=0 numeric_zero=1024 local_energy=0 exhausted=1",
                       read(joinpath(dir, "stdout-bootstrap_exhausted"), String))
        for fault in ("allocation:rank=1", "nonfinite:rank=1")
            lines = measure("PLFirstLanczos", 256, fault; summary="")
            @test !any(startswith("GC_LANCZOS_SUMMARY"), lines)
        end
        # C mVMC 1.5.0 with GC refinement and testing enabled.
        refined = measure("PLFiniteSpin", 1024, "refine_final")
        @test endswith(summary_line(refined), "sectors=0,0,0,0,970,0,54,0,0,0,0")
        @test any(contains("calls=1732 accepted=86 exact_zero=870 max_precision=128"), refined)
        records = readlines(path("refine_final"))
        @test count(startswith("C "), records) == 4*8
        snapshots = split.(filter(startswith("F1 "), records))
        @test length(snapshots) == 1024
        @test all(length(r) == 28 for r in snapshots)
        @test first(snapshots)[2:3] == ["0", "1908"]
        @test first(snapshots)[5:6] == ["1", "0000000000000132"]
        @test parse.(Float64, first(snapshots)[7:8]) ≈ [-2.4373370215691184, 0.21850153674592854] atol=1e-10
        @test all(a[3] != b[3] || a[4:end] == b[4:end]
                  for (a,b) in zip(snapshots, Iterators.drop(snapshots, 1)))
    end
end
