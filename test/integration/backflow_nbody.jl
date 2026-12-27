@testset "BackFlow N-body configuration oracle" begin
    M = MVMCOptimizers
    # A blocked creation leaves the already annihilated orbital empty.
    @test M.bf_nbody_target(UInt64(3), [(0, 0, 1, 0)], 4) == (UInt64(1), false)
    @test M.bf_nbody_target(big(3), [(0, 0, 0, 0)], 70) == (big(3), true)
    @test M.bf_nbody_target(big(3), [(0, 1, 1, 0)], 70) == ((big(1)<<70)+1, true)

    for name in ("cmp", "fsz")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256" => "NVMCSample 8",
                                  r"NDataQtySmp +1" => "NDataQtySmp 2"))
            path = joinpath(dir, "oracle.dat")
            solve(output_dir) = run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => path) do
                @test_throws ArgumentError solve(joinpath(dir, "no_terms"))
            end
            open(list, "a") do io
                println(io, "NBodyG ng.def\nNBodyInterAll ni.def")
            end
            spin = name == "fsz" ? 1 : 0
            write(joinpath(input, "ng.def"),
                  "=====\nNNBodyG 3\n=====\n=====\n=====\n1 0 0 1 $spin\n" *
                  "2 0 0 1 0 1 0 0 0\n3 0 0 1 $spin 2 0 2 0 3 1 3 1\n")
            write(joinpath(input, "ni.def"),
                  "=====\nNNBodyInterAll 1\n=====\n=====\n=====\n1 0 0 0 0 0.3 0\n")
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => "0") do
                @test solve(joinpath(dir, "plain")).status == 0
            end
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => path) do
                @test solve(joinpath(dir, "trace")).status == 0
            end
            for bin in ("001", "002"), table in ("out", "NBodyG")
                filename = "zvo_$(table)_$bin.dat"
                @test read(joinpath(dir, "plain", filename)) == read(joinpath(dir, "trace", filename))
            end
            # C reopens each bin with truncation. Include repeated samples.
            rows = split.(readlines(path))
            @test length(rows) == 32
            @test [parse(Int, r[2]) for r in rows] == repeat(0:7; inner = 4)
            @test [r[4] for r in rows] == repeat(["g", "g", "g", "h"], 8)
            @test all(r -> r[12] == "0" && parse(Float64, r[end-1]) == 0.3, rows[4:4:end])
            if haskey(ENV, "MVMC_150_BIN")
                ref = joinpath(dir, "c-oracle.dat")
                withenv("MVMC_BF_NBODY_ORACLE_DUMP" => ref) do
                    run_mvmc_150(list; opt_para=initial)
                end
                expected = split.(readlines(ref))
                @test length(expected) == length(rows)
                for (a, b) in zip(rows, expected)
                    pos = findfirst(==("base_psi"), a)
                    @test a[1:pos] == b[1:pos]
                    for k in pos+1:3:length(a)
                        @test parse.(Float64, a[k:k+1]) ≈ parse.(Float64, b[k:k+1]) atol=1e-10 rtol=1e-10
                    end
                end
            end
        end
    end
end

@testset "BackFlow N-body state and injected failures" begin
    M = MVMCOptimizers
    switch = "MVMC_BF_NBODY_STATE_CHECK"
    stage = "MVMC_BF_NBODY_INJECT_STAGE"
    term = "MVMC_BF_NBODY_INJECT_TERM"
    for name in ("cmp", "fsz")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256" => "NVMCSample 12"))
            open(io -> println(io, "NBodyG ng.def"), list, "a")
            # The mask below occupies orbital 0 and leaves orbital 1 free.
            # The first term is a scalar, the second reaches the move code.
            write(joinpath(input, "ng.def"), "=====\nNNBodyG 2\n=====\n=====\n=====\n1 0 0 0 0\n1 1 0 0 0\n")
            d = MVMCExpertModeParsers.parse_expert_mode_files(list)
            M.read_opt_para_file!(d, initial)
            MVMCExpertModeParsers.init_qp_weight!(d)
            for (flag, s, k) in (("", nothing, nothing), ("2", nothing, nothing),
                                 ("0", nothing, "0"), ("1", "candidate", nothing),
                                 ("1", "invalid", "0"), ("0", "workspace", "2"),
                                 ("0", "pfaffian", " 0"), ("0", "workspace", "+0"),
                                 ("0", "workspace", "0\n"), ("1", "workspace", "1"^21))
                withenv(switch => flag, stage => s, term => k) do
                    @test_throws ArgumentError M.bf_nbody_options(d)
                end
            end
            function cache(s, k)
                withenv(switch => "1", stage => s, term => k) do
                    M.bf_dump_cache(UInt64, d; bf_path = name == "fsz" ? :fsz : :legacy)
                end
            end
            c = cache(nothing, nothing)
            mask = UInt64(0b101010010101)
            amplitude = M.gc_amplitude!(c, mask)
            @test M.gc_nbody(c, mask, amplitude, d.nbody_g[1], 0) == 1
            u = c.backflow.updates
            @test u.regular
            @test_throws "Stale" M.gc_nbody(c, mask, (amplitude[1]+1, amplitude[2]), d.nbody_g[1], 0)
            fields = (u.pf, u.inverse, u.labels, u.reference)
            for field in (u.pair === nothing ? fields : (fields..., u.pair.reference))
                old = first(field)
                field[1] += 1
                @test_throws "Stale" M.gc_nbody(c, mask, amplitude, d.nbody_g[1], 0)
                field[1] = old
            end
            for s in ("workspace", "candidate", "pfaffian")
                probe = cache(s, "0001")
                base = M.gc_amplitude!(probe, mask)
                @test M.gc_nbody(probe, mask, base, d.nbody_g[1], 0) == 1
                @test_throws "stage=$s" M.gc_nbody(probe, mask, base, d.nbody_g[2], 1)
                if s != "workspace"
                    @test M.gc_nbody(probe, mask, base, d.nbody_g[1], 1) == 1
                end
            end
        end
    end
end

@testset "BackFlow N-body Slater and Pfaffian components" begin
    M = MVMCOptimizers
    # The two occupied labels are out of order. A zero Pfaffian is valid.
    matrix, pivots = zeros(ComplexF64, 2, 2), zeros(Int, 2)
    pf = ones(ComplexF64, 2)
    slater = ComplexF64[0, 2im, -2im, 0, 0, 0, 0, 0]
    @test M.bf_component_pf!(pf, slater, [1, 0], 2, matrix, pivots) == (0, 0)
    @test pf == [-2im, 0]
    @test M.bf_component_pf!(pf, slater, [1, 2], 2, matrix, pivots) == (3, 0)
    @test M.bf_component_pf!(pf, slater, [0, 1], 2, matrix, Int[]) == (3, 0)
    @test pf == [-2im, 0]
    for (name, cal) in (("real", 1), ("cmp", 0), ("mom", 1), ("fsz", 1))
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, cal)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256" => "NVMCSample 8"))
            path = joinpath(dir, "components")
            output_dir = joinpath(dir, "phys")
            flag = "MVMC_BF_NBODY_COMPONENT_DUMP"
            withenv(flag => path) do
                result = if cal == 1
                    run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                else
                    run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial, output_dir)
                end
                @test result.status == 0
            end
            @test isfile(path) == (name != "fsz")
            name == "fsz" && return
            fields(p) = Dict(k => parse(Float64, v) for (k, v) in split.(readlines(p)))
            report = fields(path)
            @test length(report) == 17
            for (k, v) in report
                if k == "pf_max_abs_diff"
                    @test v < 1e-10
                elseif startswith(k, "pf_invalid_") && endswith(k, "_status")
                    @test v == 3
                else
                    @test v == 0
                end
            end
            if haskey(ENV, "MVMC_150_BIN")
                ref = joinpath(dir, "components-c")
                withenv(flag => ref) do
                    run_mvmc_150(list; opt_para=initial)
                end
                expected = fields(ref)
                @test keys(expected) == keys(report)
                @test all(k -> isapprox(report[k], expected[k]; atol=1e-10), keys(report))
            end
        end
    end
end
