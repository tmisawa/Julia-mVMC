using MVMCOptimizers, Test

@testset "Grand canonical sign tables and spin projection weights" begin
    for name in ("S1", "APBC_chain")
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", name, "inputs"), input)
            list = joinpath(input, "namelist.def")
            initial = joinpath(input, "initial.def")
            params = joinpath(input, "modpara.def")
            anti = name == "S1"
            # Use all four APBC translations to include their negative signs.
            write(params, replace(read(params, String),
                r"NVMCSample +\d+" => "NVMCSample 64",
                r"NMPTrans +-1" => "NMPTrans -4",
                r"NVMCCalMode +1" => "NVMCCalMode $(Int(anti))",
                r"NSROptItrStep +\d+" => "NSROptItrStep 1",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1"))
            audit = joinpath(dir, "audit")
            spin = joinpath(dir, "spin")
            output_dir = joinpath(dir, "julia")
            withenv("MVMC_GC_INPUT_AUDIT"=>audit, "MVMC_GC_SPIN_QP_DUMP"=>spin) do
                if anti
                    run_phys_cal_from_namelist(list; mode=:cmp, opt_para=initial, output_dir)
                else
                    run_para_opt_from_namelist(list; mode=:fsz, initial_def=initial, nsteps=1, output_dir)
                end
            end
            rows = readlines(audit)
            @test first(rows) == (anti ? "orbital_mode antiparallel" : "ap_flag 1")
            @test "nslater $(anti ? 16 : 28)" in rows
            @test "negative_orbital_input_sign_count $(anti ? 0 : 6)" in rows
            @test "negative_qptrans_sign_count $(anti ? 0 : 6)" in rows
            @test count(startswith("ORBITAL "), rows) == (anti ? 16 : 28)
            @test (anti ? "ORBITAL 0 4 0 1" : "TRANS 3 3 2 -1") in rows
            qp = readlines(spin)
            g, q = anti ? (16, 16) : (1, 4)
            @test first(qp) == "GC_SPIN_QP_V1 G $g Q $q"
            @test length(qp) == q+1
            for i in 0:q-1
                fields = split(qp[i+2])
                @test fields[1:2] == [string(i), string(i % g)]
                @test all(x -> occursin(r"^-?0x[0-9a-f.]+p[+-]\d+$", x), fields[3:end])
                cs, cc, ss, wr, wi = parse.(Float64, fields[3:end])
                @test cc+ss ≈ 1
                @test cs^2 ≈ cc*ss
                @test iszero(wi)
                @test anti ? isfinite(wr) : wr == 1
            end
            if haskey(ENV, "MVMC_150_BIN")
                withenv("MVMC_GC_INPUT_AUDIT"=>audit*".c", "MVMC_GC_SPIN_QP_DUMP"=>spin*".c") do
                    run_mvmc_150(list; opt_para=initial)
                end
                @test read(audit) == read(audit*".c")
                # Only C builds with -DTesting=ON provide GCTestDumpSpinQP.
                if isfile(spin*".c")
                    expected = readlines(spin*".c")
                    @test first(qp) == first(expected)
                    @test length(expected) == length(qp)
                    for (a, b) in zip(qp[2:end], expected[2:end])
                        @test split(a)[1:2] == split(b)[1:2]
                        @test parse.(Float64, split(a)[3:end]) ≈
                              parse.(Float64, split(b)[3:end]) rtol=2e-14 atol=1e-16
                    end
                end
            end
        end
    end
end
