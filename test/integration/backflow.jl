using Test
using MVMCOptimizers
using MVMCExpertModeParsers

include("backflow_inputs.jl")
include("backflow_replay.jl")
include("backflow_transactions.jl")
include("backflow_dumps.jl")
include("backflow_nbody.jl")
include("backflow_dispatch.jl")
include("backflow_sr.jl")
include("backflow_multiqp.jl")
include("backflow_canonical_green.jl")
include("backflow_fsz_recovery.jl")
include("backflow_fsz_checks.jl")
include("backflow_inverse_profile.jl")
include("backflow_two_body_checks.jl")
include("backflow_two_body_profile.jl")
include("lanczos_rejections.jl")

@testset "BackFlow affected rows across configuration changes" begin
    M = MVMCOptimizers
    for name in ("real", "cmp", "mom", "fsz")
        mktempdir() do dir
            (; list, initial) = prepare_backflow(dir, name, 1)
            data = MVMCExpertModeParsers.parse_expert_mode_files(list)
            M.read_opt_para_file!(data, initial)
            MVMCExpertModeParsers.init_qp_weight!(data)
            anti = data.i_flg_orbital_general == 0
            L = data.modpara.nsite
            nq = length(data.qp_weights.qp_full_weight)
            withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ" => nothing) do
                expected = name == "fsz" ? :fsz : name == "mom" ? :canonical : :legacy
                @test M.init_backflow_path(data, M.serial_context()) == expected
            end
            function setup(update_rows)
                backflow = M.BackflowBasis(data; update_rows, timer=M.CTimer(update_rows))
                slater = zeros(ComplexF64, nq * (2L)^2)
                return (; data, backflow, slater, anti)
            end
            rows, full = setup(true), setup(false)
            # Include jumps between unrelated configurations, reversal to a
            # prior state, and a repeated evaluation with no changed sites.
            masks = [bits for bits in 0:(1 << 2L)-1 if count_ones(bits) == L &&
                     (!anti || count_ones(bits >> L) == L÷2)]
            append!(masks, [masks[1], masks[2], masks[1], masks[1]])
            for bits in masks
                ele_num = [Int(isodd(bits >> i)) for i in 0:2L-1]
                ele_idx = findall(==(1), ele_num) .- 1
                cfg = (; ele_num, ele_idx)
                M.bf_slater!(rows, cfg, L, L)
                M.bf_slater!(full, cfg, L, L)
                @test all(M.gc_slater(rows, q, i, j) == M.gc_slater(full, q, i, j)
                          for q in 1:nq, i in ele_idx, j in ele_idx)
            end
            @test !any(rows.backflow.affected)
            @test all(full.backflow.affected)
            @test any(!iszero, rows.slater)
            for id in (91, 92)
                @test rows.backflow.timer.elapsed_ns[id+1] > 0
                @test full.backflow.timer.elapsed_ns[id+1] == 0
            end
        end
    end
end

@testset "BackFlow reference and pending rows for $name" for name in ("real", "cmp", "fsz")
    M = MVMCOptimizers
    mktempdir() do dir
        (; input, list, initial) = prepare_backflow(dir, name, 1)
        fsz = name == "fsz"
        if fsz
            file = joinpath(input, "modpara.def")
            write(file, replace(read(file, String), "NMPTrans -1" => "NMPTrans -2"))
            trans = joinpath(input, "qptransidx.def")
            write(trans, replace(read(trans, String), r"(?m)^ *1 +5 +0 +1 *$" => "1 5 0 -1"))
        end
        data = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(data, initial)
        MVMCExpertModeParsers.init_qp_weight!(data)
        L = data.modpara.nsite
        data.modpara.nelec = L÷2
        nq = length(data.qp_weights.qp_full_weight)
        @test nq == (fsz ? 2 : 1)
        function cache(path)
            slater_matrix = (; slater_elm=zeros(ComplexF64, nq*(2L)^2))
            electron_config = (; counter=zeros(Int, 6))
            state = (; slater_matrix, electron_config)
            bf_checks = path === :fsz ? M.BFCheckOptions(check_pf=true, check_inverse=true,
                check_columns=true, check_affected=true, check_green=true) : nothing
            return M.GrandCanonicalCache(UInt64, data, state; bf_path=path, bf_checks)
        end
        full, rows = cache(:canonical), cache(fsz ? :fsz : :legacy)
        @test full.backflow.updates === nothing
        u = rows.backflow.updates
        masks = [UInt64(bits) for bits in 0:(1 << 2L)-1 if count_ones(bits) == L &&
                 (fsz || count_ones(bits >> L) == L÷2)]
        current = masks[57]
        accepted = rejected = direct = 0
        checked_trial = checked_inverse = false
        for (i, proposed) in enumerate(masks)
            current == proposed && continue
            exact, proj = M.gc_amplitude!(full, proposed)
            value, x = M.bf_trial!(u, rows, current, proposed)
            if fsz
                @test value ≈ exact rtol=2e-10 atol=1e-11
            else
                # The legacy path now factors the same sorted pairing
                # block as a clean build, even after rejected moves.
                @test value == exact
            end
            @test proj == x
            u.path == :direct && (direct += 1)
            if fsz && !checked_trial && u.path === :optimized
                saved = u.columns[1,1,1]
                u.columns[1,1,1] += 1
                @test_throws "column mismatch" M.bf_check_fsz_columns!(u.check, u, current, proposed)
                u.columns[1,1,1] = saved
                @test_throws "projected amplitude mismatch" M.bf_check_fsz_trial!(
                    u.check, u, current, proposed, value+1)
                checked_trial = true
            end
            if iseven(i) && !iszero(exact)
                M.bf_accept!(u, rows, proposed)
                accepted += u.anchor == proposed
                if fsz && !checked_inverse && u.anchor == proposed
                    saved = u.inverse[1,1,1]
                    u.inverse[1,1,1] += 1
                    @test_throws "inverse mismatch" M.bf_check_fsz_inverse!(u.check, u, proposed)
                    u.inverse[1,1,1] = saved
                    checked_inverse = true
                end
                current = proposed
            else
                rejected += u.path === :optimized
            end
            if i % 17 == 0
                # Jump from the current channel state to a full evaluation
                # after a mix of accepted, rejected and direct proposals.
                empty!(rows.amplitudes)
                check = masks[mod1(i+73, length(masks))]
                @test M.gc_amplitude!(rows, check) == M.gc_amplitude!(full, check)
            end
        end
        @test min(accepted, rejected, direct) > 0
        if fsz
            @test checked_trial && checked_inverse
        else
            # Cross-spin Green probes leave the fixed-Sz subspace.
            off_sector = UInt64((1 << L) - 1)
            @test iszero(first(M.bf_trial!(u, rows, current, off_sector)))
            @test u.path === :direct
        end
    end
end

@testset "General-orbital BackFlow optimization flags" begin
    for cal in (0, 1)
        mktempdir() do dir
            (; input, list, initial) = prepare_backflow(dir, "fsz", cal)
            # Use a single OrbitalGeneral block to control both spin sectors.
            write(list, replace(read(list, String),
                r"(?m)^ +Orbital(Parallel)? +.*$" => "",
                "# OrbitalGeneral" => "OrbitalGeneral"))
            files = ("gutzwilleridx.def", "jastrowidx.def", "orbitalidxgen.def", "bf.def")
            for file in files
                path = joinpath(input, file)
                write(path, replace(read(path, String),
                    r"(?m)^([ \t]*\d+[ \t]+)1[ \t]*$" => s"\g<1>0"))
            end
            parse_input() = MVMCExpertModeParsers.parse_expert_mode_files(list)
            external = haskey(ENV, "MVMC_150_BIN")
            if cal == 1
                @test !any(parse_input().optimization_flags)
                external && run_mvmc_150(list; opt_para=initial)
            else
                @test_throws "BackFlow FSZ optimization requires" parse_input()
                if external
                    @test_throws ProcessFailedException run_mvmc_150(list; opt_para=initial)
                end
                for file in ("bf.def", "orbitalidxgen.def")
                    path = joinpath(input, file)
                    fixed = read(path, String)
                    write(path, replace(fixed, r"(?m)^([ \t]*9[ \t]+)0[ \t]*$" => s"\g<1>1"))
                    @test count(parse_input().optimization_flags) == 2
                    external && run_mvmc_150(list; opt_para=initial)
                    write(path, fixed)
                end
            end
        end
    end
end

@testset "BackFlow signed bonds, compact groups and SR" begin
    for name in ("real", "cmp", "mom", "fsz", "fixed"), cal in (0, 1)
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, name, cal)
            output_dir=joinpath(dir, "julia")
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            if cal==1
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
                tables=("out", "cisajs", "cisajscktalt")
            else
                run_para_opt_from_namelist(
                    list;
                    mode,
                    nsteps = 3,
                    initial_def = initial,
                    output_dir,
                )
                tables=("out", "var", "opt")
            end
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in tables
                ref=numbers(joinpath(bf, "$name$(cal)_$table.dat"))
                c=table=="opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native=cal==1 ? c : replace(c, "_001"=>"")
                @test numbers(joinpath(output_dir, native)) ≈ ref atol=1e-9 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ ref atol=1e-9 rtol=0
                end
            end
        end
    end
    mktempdir() do dir
        (; input, list)=prepare_backflow(dir, "mom", 1)
        for (file, from, to) in (
            ("rangebf.def", "0 5 1 -1", "0 5 1 1"),
            ("rangebf.def", "0 0 0 1", "0 0 0 -1"),
            ("rangebf.def", "0 1 1 1", "0 1 1"),
            ("bf.def", "BFCompact 1", "BFCompact 2"),
            ("bf.def", "9 1", "8 1"),
        )
            path=joinpath(input, file)
            original=read(path, String)
            write(path, replace(original, from=>to))
            @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(list)
            write(path, original)
        end
    end
end

@testset "BackFlow SR cutoff includes the legacy fixed imaginary direction" begin
    for cg in (0, 2), force in (nothing, "0", "1")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, "cmp", 0)
            # Keep the first translation (identity with positive signs) in the
            # antiperiodic input and remove the seven correlation parameters.
            write(list, replace(read(list, String), r"(?m)^ *(Gutzwiller|Jastrow) .*\n" => ""))
            values = split(read(initial, String))
            start = 6 + 7 * 3 + 1  # Six header fields and seven parameter triples.
            values[start] = "2.0"
            write(initial, join([values[1:6]; values[start:end]], " ") * "\n")
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String),
                r"NSROptItrStep +\d+" => "NSROptItrStep 1",
                r"DSROptRedCut +[.0-9]+" => "DSROptRedCut 0.05",
                r"NSRCG +\d+" => "NSRCG $cg"))
            output_dir = joinpath(dir, "julia")
            info(path) = parse.(Float64, split(readlines(joinpath(path, "zvo_SRinfo.dat"))[2]))
            withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ" => force) do
                run_para_opt_from_namelist(list; mode, nsteps=1, initial_def=initial, output_dir)
                row = info(output_dir)
                legacy = force != "1"
                @test row[1:4] == (legacy ? [22, 20, 1, 23] : [22, 28, 1, 15])
                @test row[5] ≈ (legacy ? 2.96133 : 2.07897) rtol=5e-6
                @test row[6] ≈ (legacy ? 0.0491521 : 0.0) rtol=5e-6
                @test row[8] == (legacy ? 4 : 0)
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    ref = joinpath(input, "output")
                    @test row[1:8] ≈ info(ref)[1:8] rtol=1e-6
                    opt(path) = parse.(Float64, split(read(joinpath(path, "zqp_opt.dat"), String)))
                    @test opt(output_dir) ≈ opt(ref) rtol=1e-7
                end
            end
        end
    end
end

@testset "BackFlow Power-Lanczos" begin
    for name in ("real", "cmp", "fsz")
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, name, 1)
            output_dir=joinpath(dir, "julia")
            params=joinpath(input, "modpara.def")
            write(
                params,
                replace(read(params, String), r"NLanczosMode +0"=>"NLanczosMode 1"),
            )
            run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            numbers(path) = parse.(Float64, split(last(readlines(path))))
            for table in ("ls_out", "ls_qqqq", "ls_support")
                ref=numbers(joinpath(bf, "$(name)_$table.dat"))
                file="zvo_$(table)_001.dat"
                @test numbers(joinpath(output_dir, file)) ≈ ref atol=1e-9 rtol=0 nans=true
                if external
                    @test numbers(joinpath(input, "output", file)) ≈ ref atol=1e-9 rtol=0 nans=true
                end
            end
        end
    end
end

@testset "Spin-changing NBodyG and NBodyInterAll" begin
    for backflow in (false, true)
        mktempdir() do dir
            (; bf, input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
            if !backflow
                write(list, replace(read(list, String), r"(?m)^BF.*$" => ""))
                v = split(read(initial, String))
                write(initial, join(vcat(v[1:69], v[100:end]), " "), "\n")
            end
            open(list, "a") do io
                println(io, "NBodyG ng.def\nNBodyInterAll ni.def")
            end
            flip = "3 0 0 1 1 2 0 2 0 3 1 3 1"
            adj = "3 3 1 3 1 2 0 2 0 1 1 0 0"
            write(joinpath(input, "ng.def"),
                  "=====\nNNBodyG 4\n=====\n=====\n=====\n1 0 0 1 1\n2 0 0 1 1 1 1 0 0\n$flip\n$adj\n")
            write(joinpath(input, "ni.def"),
                  "=====\nNNBodyInterAll 2\n=====\n=====\n=====\n$flip 0.3 0.2\n$adj 0.3 -0.2\n")
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para=initial)
            output_dir = joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in ("out", "NBodyG")
                file = "zvo_$(table)_001.dat"
                oracle = joinpath(bf, "spinflip_$(backflow)_$table.dat")
                if external
                    @test numbers(joinpath(input, "output", file)) ≈ numbers(oracle) atol=1e-9 rtol=0
                end
                @test numbers(joinpath(output_dir, file)) ≈ numbers(oracle) atol=1e-9 rtol=0
            end
        end
    end
end

@testset "Real general-orbital BackFlow with complex hopping" begin
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        for name in ("orbitalidx.def", "orbitalidxpara.def")
            file = joinpath(input, name)
            write(file, replace(read(file,String), r"ComplexType +1" => "ComplexType 0"))
        end
        params = String.(split(read(initial,String)))
        params[8:3:end] .= "0"
        write(initial, join(params," "), "\n")
        file = joinpath(input,"trans.def")
        rows = readlines(file)
        for (i, y) in ((10,0.15), (11,-0.15))
            fields = String.(split(rows[i]))
            fields[end] = string(y)
            rows[i] = join(fields," ")
        end
        write(file, join(rows,"\n"), "\n")
        output_dir = joinpath(dir, "native")
        run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
        numbers(path) = parse.(Float64, split(read(joinpath(path, "zvo_out_001.dat"), String)))
        # C 1.5.0 reports a nonzero imaginary part of the sampled local energy.
        expected = [-0.719557253439486, -0.00386505407999804, 6.037179748255985,
                    10.659120871340674, -1.65625, 3.375]
        @test numbers(output_dir) ≈ expected atol=1e-9
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list; opt_para=initial)
            @test numbers(joinpath(input, "output")) ≈ expected atol=1e-9
        end
    end
end

@testset "Seeded PhysCal without an initial parameter file" begin
    mktempdir() do dir
        (; input, list, mode) = prepare_backflow(dir, "real", 1)
        output_dir = joinpath(dir, "native")
        result = run_phys_cal_from_namelist(list; mode, opt_para=nothing, output_dir)
        @test result.status == 0
        @test result.n_para_consumed == 0
        numbers(path) = parse.(Float64, split(read(joinpath(path,"zvo_out_001.dat"), String)))
        expected = [6.691949543745406, 0.0, 64.28300275511795, 0.435459155233529, 0.0, 0.0]
        @test numbers(output_dir) ≈ expected atol=1e-9
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list)
            @test numbers(joinpath(input, "output")) ≈ expected atol=1e-9
        end
    end
end

@testset "BackFlow sampler drift" begin
    for (name, lanczos, switch, enabled) in (
        ("real", 1, nothing, true),
        ("cmp", 1, nothing, true),
        ("real", 1, "0", false),
        ("cmp", 0, "1", true),
        ("real", 0, nothing, false),
        ("fsz", 1, nothing, false),
    )
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String),
                r"NLanczosMode +0" => "NLanczosMode $lanczos",
                r"NDataQtySmp +1" => "NDataQtySmp 2"))
            output_dir = joinpath(dir, "native")
            external = haskey(ENV, "MVMC_150_BIN")
            withenv("MVMC_SAMPLER_DRIFT_LOG"=>switch, "MVMC_SAMPLER_REPAIR"=>"0") do
                run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                external && run_mvmc_150(list; opt_para=initial)
            end
            file = "sampler_drift_r0000.dat"
            native = joinpath(output_dir, file)
            oracle = joinpath(input, file)
            @test isfile(native) == enabled
            external && @test isfile(oracle) == enabled
            enabled || return
            lines = readlines(native)
            @test length(lines) == 14
            @test lines[5] == "# B bin lanczosRejectRebuild lanczosRejectNonfinite"
            @test last(lines) == "F refreshTotal 0"
            for bin in 0:1
                i = 6+4bin
                @test parse.(Float64, split(lines[i])[2:end]) ≈ [bin,256,0,0,0,0,0,0,0,0] atol=1e-12
                @test lines[i+3] == "B $bin 0 0"
            end
            if external
                ref = readlines(oracle)
                for (i, line) in enumerate(lines)
                    if startswith(line, "Q ")
                        @test parse.(Float64, split(line)[2:end]) ≈ parse.(Float64, split(ref[i])[2:end]) atol=1e-12
                    else
                        @test line == ref[i]
                    end
                end
            end
        end
    end
    for (name, key) in (("fsz", "MVMC_SAMPLER_DRIFT_LOG"), ("real", "MVMC_SAMPLER_REPAIR"))
        mktempdir() do dir
            (; list, initial, mode) = prepare_backflow(dir, name, 1)
            withenv(key=>"1") do
                @test_throws ArgumentError run_phys_cal_from_namelist(
                    list; mode, opt_para=initial, output_dir=joinpath(dir, "native"),
                )
            end
        end
    end
end

@testset "BackFlow Lanczos rejection limit" begin
    check = MVMCOptimizers.check_backflow_rejections
    @test_throws ErrorException check(0, 0, true)
    @test_throws ErrorException check(99, 1, true)
    @test_logs (:warn, r"rejected 1/100") check(100, 1, true)
    @test_logs check(100, 1, false)
end

@testset "BackFlow drift thresholds and bin reset" begin
    drift = MVMCOptimizers.SamplerRepair(;
        enabled=false, logging=true, backflow=true, stored=Float64[], reference=Float64[],
    )
    for delta in (0.0, 1e-5, 0.01, 1.5, Inf)
        MVMCOptimizers.record_drift!(drift, 1.0, 0.5, 3.0 + delta)
    end
    @test drift.samples == 5
    @test drift.nonfinite == 1
    @test drift.max_drift == 1.5
    @test drift.drift_counts == [3, 2, 1]
    drift.lanczos_rejects[2] = 1
    MVMCOptimizers.reset_repair_bin!(drift, 1)
    @test drift.lanczos_rejects == [0, 0]
    @test drift.samples == drift.nonfinite == drift.max_drift == 0
end

@testset "BackFlow SR-CG" begin
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "real", 0)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), r"NSRCG +0" => "NSRCG 1",
                              r"DSROptStaDel +[0-9.]+" => "DSROptStaDel 0.5"),
              "\nNSROptCGMaxIter 4000\nDSROptCGTol 1e-10\n")
        output_dir = joinpath(dir, "native")
        result = run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial, output_dir)
        @test result.status == 0
        energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
        # Iterative SR stops at a residual threshold and can differ in iteration count.
        @test energies ≈ [-2.976513665654313, -3.087577562058266, -3.240738409341258] atol=1e-7 rtol=0
    end
end

@testset "BackFlow canonical sampler switch" begin
    mktempdir() do dir
        (; bf, list, initial, mode) = prepare_backflow(dir, "real", 1)
        output_dir = joinpath(dir, "native")
        measure() = run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ" => "invalid") do
            @test_throws "MVMC_BF_FORCE_CANONICAL_NONFSZ accepts only 0 or 1" measure()
        end
        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ" => "1") do
            @test measure().status == 0
            numbers(path) = parse.(Float64, split(read(path, String)))
            @test numbers(joinpath(output_dir, "zvo_out_001.dat")) ≈
                  numbers(joinpath(bf, "real1_out.dat")) atol=1e-9 rtol=0
        end
    end
end

@testset "BackFlow profiling in the C timing report" begin
    M = MVMCOptimizers
    ctx = M.serial_context()
    data = (; bf_params=[1.0])
    for flag in (nothing, "", "0", "00", "foo", "1", " -2")
        withenv("MVMC_BF_PROFILE" => flag) do
            enabled = flag in ("1", " -2")
            @test (M.profile_bf_timer(M.CTimer(true), data, ctx).profile !== nothing) == enabled
            @test M.profile_bf_timer(M.CTimer(false), data, ctx).profile === nothing
            @test M.profile_bf_timer(M.CTimer(true), (; bf_params=[]), ctx).profile === nothing
        end
    end
    @test M.bf_hist_bin.([0, 16, 17, 32, 33, 64, 65, 128, 129, 256, 257]) ==
        [1, 17, 18, 18, 19, 19, 20, 20, 21, 21, 22]
    @test M.bf_ratio_bin.([0, 1, 2, 4, 8, 12, 15, 16], 16) == collect(1:8)
    function profile(dir)
        report = read(joinpath(dir, "zvo_CalcTimer.dat"), String)
        @test occursin("BF profile counters (MVMC_BF_PROFILE=1)", report)
        counts = Dict(parse(Int, m[2]) => (rstrip(m[1]), parse(Int, m[3]))
            for m in eachmatch(r"(?m)^    BF (.+?)\[(9\d\d)\] +(\d+)$", report))
        stats = filter(l -> occursin("BF-FSZ sample", l) &&
            (occursin("stats", l) || occursin("hist", l)), split(report, '\n'))
        return counts, stats
    end
    withenv("MVMC_BF_PROFILE" => "1", "MVMC_C_TIMER" => "1",
            "MVMC_BF_FSZ_PF_UPDATE_KFULL" => "4",
            "MVMC_BF_FORCE_CANONICAL_NONFSZ" => nothing) do
        for (name, cal) in (("real", 1), ("cmp", 0), ("mom", 1), ("fsz", 1), ("fixed", 0))
            mktempdir() do dir
                (; input, list, initial, mode) = prepare_backflow(dir, name, cal)
                output_dir = joinpath(dir, "julia")
                if cal == 1
                    run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                else
                    run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial, output_dir)
                end
                rows, stats = profile(output_dir)
                @test Dict(i => label for (i, (label, _)) in rows) == Dict(M.BF_PROFILE_LABELS)
                n(i) = last(rows[i])
                @test n(931) >= n(930) > 0
                @test sum(n, 932:935) == sum(n, 936:939)
                for i in (910, 920)
                    @test n(i) == n(i+1) + n(i+2)
                    @test n(i+3) >= n(i+4)
                end
                for i in (940, 945)
                    @test n(i) == n(i+1) + n(i+2)
                    @test n(i+2) == n(i+3) + n(i+4)
                end
                for i in (970, 980)
                    @test n(i+4) == n(i+2) + n(i+3)
                    @test n(i) >= n(i+1)
                end
                if mode == :fsz
                    @test length(stats) == 5
                    calls = parse(Int, match(r"calls=(\d+)", first(stats))[1])
                    @test calls > 0
                    report = read(joinpath(output_dir, "zvo_CalcTimer.dat"), String)
                    function paths(stage)
                        line = only(filter(l -> occursin("BF-FSZ $stage paths", l), split(report, '\n')))
                        @test endswith(line, "kFull:4")
                        return [parse(Int, m[1]) for m in eachmatch(r":(\d+)", line)][1:3]
                    end
                    sample = paths("sample Pfaffian")
                    @test sum(sample) == calls
                    @test sample[1] > 0 && sample[2] > 0
                    @test sum(paths("accepted inverse")) in 1:calls
                    @test sum(paths("green Pfaffian")) > 0
                    for line in stats[3:end]
                        @test sum(parse(Int, m[1]) for m in eachmatch(r":(\d+)", line)) == calls
                    end
                else
                    @test isempty(stats)
                    @test n(940) > 0
                    if name == "mom"
                        @test n(945) > 0 && n(985) > 0 && n(987) == 0
                    else
                        @test n(910) > 0 && n(987) == n(942) && n(988) == n(943)
                    end
                end
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    ref, hist = profile(joinpath(input, "output"))
                    @test keys(ref) == keys(rows)
                    @test all(first(ref[i]) == first(rows[i]) for i in keys(rows))
                    @test hist == stats
                    # C 1.5.0 leaves the complex hopping counters at zero.
                    ids = (mode == :real ? 940 : 945):949
                    @test all(ref[i] == rows[i] for i in (ids..., 987, 988))
                end
            end
        end
    end
end

@testset "BackFlow legacy proposal and rejection checks" begin
    M = MVMCOptimizers
    ctx = M.serial_context()
    for flag in (nothing, "", "0", "000", "x", "  +1", "-2ignored")
        withenv("MVMC_BF_PF_UPDATE_CHECK"=>flag, "MVMC_BF_SAMPLER_REBUILD_CHECK"=>nothing) do
            enabled = flag in ("  +1", "-2ignored")
            @test (M.bf_check_options(ctx, :legacy) !== nothing) == enabled
            @test M.bf_check_options(ctx, :canonical) === nothing
            @test M.bf_check_options(ctx, :fsz) === nothing
        end
    end
    function read_checks(path)
        lines = filter(startswith("info: BF pf-update check ("), readlines(path))
        return map(lines) do line
            @test endswith(line, "(tolerance warnings hopping=0 exchange=0)")
            @test all(m -> parse(Float64, m[1]) <= 1e-6, eachmatch(r"maxdev=([0-9.e+\-]+)", line))
            counts = [parse(Int, m[1]) for m in eachmatch(r"(?:proposal|accept|reject)=(\d+)", line)]
            @test length(counts) == 6
            @test counts[1] == counts[2]+counts[3] > 0
            @test counts[4] == counts[5]+counts[6] > 0
            return (first(split(line, " hopping")), counts)
        end
    end
    function read_rebuilds(path)
        return map(readlines(path * ".rank0")) do row
            values = split(row)
            fields = Dict(zip(values[1:2:end], values[2:2:end]))
            @test length(fields) == 19
            @test fields["qp_count"] == fields["nqp_full"] == "1"
            @test all(parse(Float64, v) < 1e-8 for (k,v) in fields if startswith(k, "max_"))
            @test parse(Int, fields["row_select_adds"]) >=
                  parse(Int, fields["row_select_low_count_adds"]) >= 0
            counts = [parse(Int, fields[k]) for k in ("proposals", "accepts", "rejects")]
            return (; counts, rows = parse(Int, fields["row_select_adds"]),
                     partial = parse(Int, fields["row_select_low_count_adds"]))
        end
    end
    withenv("MVMC_BF_PF_UPDATE_CHECK"=>"1", "MVMC_BF_FORCE_CANONICAL_NONFSZ"=>"0") do
        for (name, cal) in (("real", 1), ("cmp", 0))
            mktempdir() do dir
                (; input, list, initial, mode) = prepare_backflow(dir, name, cal)
                file = joinpath(input, "modpara.def")
                write(file, replace(read(file, String), "NExUpdatePath 0"=>"NExUpdatePath 1"))
                log = joinpath(dir, "stderr")
                dump = joinpath(dir, "state")
                output_dir = joinpath(dir, "results")
                withenv("MVMC_BF_SAMPLER_REBUILD_CHECK"=>dump) do
                    redirect_stdio(stderr=log) do
                        if cal == 1
                            run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                        else
                            run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial, output_dir)
                        end
                    end
                end
                checks = read_checks(log)
                rebuilds = read_rebuilds(dump)
                @test length(checks) == (cal == 1 ? 1 : 3)
                @test cumsum([r.counts for r in rebuilds]) == [counts[1:3] for (_,counts) in checks]
                @test all(r -> r.rows > 0, rebuilds)
                @test all(n -> n > 0, last(last(checks)))
                @test all(i -> all(checks[i][2] .> checks[i-1][2]), 2:length(checks))
                if haskey(ENV, "MVMC_150_BIN")
                    ref = joinpath(dir, "oracle")
                    withenv("MVMC_BF_SAMPLER_REBUILD_CHECK"=>ref) do
                        redirect_stdio(stderr=ref) do
                            run_mvmc_150(list; opt_para=initial)
                        end
                    end
                    @test checks == read_checks(ref)
                    @test rebuilds == read_rebuilds(ref)
                end
            end
        end
    end
end

@testset "General BackFlow particle labels" begin
    M = MVMCOptimizers
    for site in (1, 3)
        idx = [1, 0, site, 2]
        spin = [0, 0, 1, 1]
        cfg = fill(-1, 8)
        for a in eachindex(idx)
            cfg[idx[a]+4spin[a]+1] = a-1
        end
        occupied = cfg .>= 0
        M.bf_permute_particle_labels!(idx, cfg, spin, 4)
        @test idx == [site, 0, 1, 2]
        @test spin == [1, 0, 0, 1]
        @test (cfg .>= 0) == occupied
        @test [cfg[idx[a]+4spin[a]+1] for a in eachindex(idx)] == 0:3
        M.bf_permute_particle_labels!(idx, cfg, spin, 4)
        # After the first swap, label 1 is the first opposite spin.
        @test spin == [0, 1, 0, 1]
        @test [cfg[idx[a]+4spin[a]+1] for a in eachindex(idx)] == 0:3
    end
    @test_throws ErrorException M.bf_permute_particle_labels!([0, 1], [0, 1, -1, -1], [1, 1], 2)
end

@testset "General BackFlow update controls" begin
    M = MVMCOptimizers
    ctx = M.serial_context()
    flags = ("PF_UPDATE_CHECK", "INV_UPDATE_CHECK", "AFFECTED_CHECK", "MATRIX_FREE_CHECK",
             "GREEN_REBUILD_CHECK", "SAMPLING_REJECT_CHECK", "PF_UPDATE_FORCE_FALLBACK",
             "INV_UPDATE_FORCE_FALLBACK", "PERMUTE_PARTICLE_LABELS")
    for flag in flags
        withenv("MVMC_BF_FSZ_" * flag => " -10foo") do
            @test M.bf_check_options(ctx, :fsz) !== nothing
        end
    end
    for option in ("checks", "PF_UPDATE_FORCE_FALLBACK", "INV_UPDATE_FORCE_FALLBACK",
                   "SAMPLING_REJECT_CHECK", "PERMUTE_PARTICLE_LABELS")
        controls = ["MVMC_BF_FSZ_" * flag => (flag == option || flag in flags[1:5] ? "1" : "0")
                    for flag in flags]
        withenv(controls..., "MVMC_BF_PROFILE"=>"1", "MVMC_C_TIMER"=>"1",
                "MVMC_BF_FSZ_PF_UPDATE_KFULL"=>"32") do
            mktempdir() do dir
                (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
                # The optimized restart has nearly dependent orbitals.
                # Exercise both solvers on a nonsingular complex trial.
                values = parse.(Float64, split(read(initial, String)))
                for i in 100:3:length(values)
                    values[i] = sin(i*i)
                    values[i+1] = cos(3i*i)
                end
                write(initial, join(values, " ")*"\n")
                output_dir = joinpath(dir, "julia")
                result = run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                @test result.status == 0
                report = readlines(joinpath(output_dir, "zvo_CalcTimer.dat"))
                function paths(stage)
                    lines = filter(l -> occursin("BF-FSZ $stage paths", l), report)
                    isempty(lines) && return [0, 0, 0]
                    return [parse(Int, m[1]) for m in eachmatch(r":(\d+)", only(lines))][1:3]
                end
                sample = paths("sample Pfaffian")
                green = paths("green Pfaffian")
                inverse = paths("accepted inverse")
                @test sum(sample) > 0 && sum(green) > 0
                if option == "PF_UPDATE_FORCE_FALLBACK"
                    @test sample[1] == green[1] == 0
                    @test min(sample[3], green[3]) > 0
                elseif option == "INV_UPDATE_FORCE_FALLBACK"
                    @test sample[1] > 0 && inverse[1] == 0 && inverse[3] > 0
                elseif option == "SAMPLING_REJECT_CHECK"
                    @test iszero(inverse)
                else
                    @test min(sample[1], green[1], inverse[1]) > 0
                end
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    numbers(path) = parse.(Float64, split(read(joinpath(path,"zvo_out_001.dat"), String)))
                    @test numbers(output_dir) ≈ numbers(joinpath(input, "output")) atol=1e-9 rtol=0
                end
            end
        end
    end
end
