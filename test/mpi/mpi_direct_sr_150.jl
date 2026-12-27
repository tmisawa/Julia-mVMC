# mpiexec -n 4 julia -t1 --project=. test/mpi/mpi_direct_sr_150.jl
# Two chains, each with two ranks. Five samples gives an uneven partition,
# and a single sample leaves one rank with no local O columns.
using MPI
using MVMCOptimizers
using Test
using Random
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters

include(joinpath(@__DIR__, "..", "integration", "backflow_inputs.jl"))

struct InitialSites <: AbstractRNG
    draws::Vector{UInt32}
end
Random.rand(rng::InitialSites, ::Type{UInt32}) = popfirst!(rng.draws)

# Two projections and four ranks. Only rank 1 sees the singular first
# proposal. Both empty ranks must redraw too, without touching a QP plane.
function check_initial_vote(rank)
    M = MVMCOptimizers
    ctx = M.build_parallel_context(4)
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite=2, nelec=1, nsplit_size=4)
    for check_only in (false, true)
        state = M.VMCOptimizationState(2, 1, 0, 0, 2, 1, !check_only, false)
        sm = state.slater_matrix
        for (q, a) in enumerate((1, 0))
            A = ComplexF64[0 0 a 0; 0 0 0 2; -a 0 0 0; 0 -2 0 0]
            sm.slater_elm[(q-1)*16+1:q*16] .= vec(transpose(A))
        end
        fill!(sm.pf_m, 17)
        idx = zeros(Int, 2)
        # The real sampler also exercises a valid final (100th) attempt.
        rejected = check_only ? 99 : 1
        rng = InitialSites([zeros(UInt32, 2rejected); UInt32[1, 1]])
        status = M.make_initial_sample!(idx, zeros(Int, 4), zeros(Int, 4), Int[],
                                       data, state, rng; check_only, ctx)
        @test status == 0
        @test idx == [1, 1]
        @test isempty(rng.draws)
        @test findall(!=(17), sm.pf_m) == (check_only || rank >= 2 ? Int[] : [rank+1])
    end
end

# Only rank zero owns a projection. All four ranks must still take the
# same pair-spin-flip decisions and participate in the acceptance vote.
function check_weighted_block(rank)
    source = joinpath(@__DIR__, "..", "integration", "reference")
    fixture = joinpath(source, "heisenberg_chain_fsz", "physcal_ref")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(fixture, "inputs"), input)
        cp(joinpath(source, "mvmc150", "weights.def"), joinpath(input, "weights.def"))
        list = joinpath(input, "namelist.def")
        open(io -> println(io, "InUpdateWeight weights.def"), list, "a")
        para = joinpath(input, "modpara.def")
        write(para, replace(read(para, String), r"NSplitSize\s+1" => "NSplitSize 4"))
        opt_para = joinpath(fixture, "zqp_opt.dat")
        output_dir = joinpath(dir, "out")
        withenv("VMC_BLOCK_UPDATE_SIZE" => "1") do
            result = run_phys_cal_from_namelist(list; mode=:fsz, opt_para, output_dir)
            @test result.status == 0
        end
        rank == 0 || return
        table = joinpath(output_dir, "zvo_out_001.dat")
        oracle = joinpath(source, "mvmc150", "weighted_out.dat")
        numbers(path) = parse.(Float64, split(read(path, String)))
        @test numbers(table) ≈ numbers(oracle) rtol=0 atol=1e-9
        timing = last(readlines(joinpath(output_dir, "zvo_time_001.dat")))
        @test split(first(split(timing, ':'))) ==
            split("00001 0.00000 0.40169 0.18717 0 356 187 0.01674 717")
    end
end

function compare_split_sr(model, mode, samples, rank)
    mktempdir() do dir
        fixture = "$(model)_chain_$(mode)"
        source = joinpath(@__DIR__, "..", "integration", "reference", fixture, "inputs")
        input = joinpath(dir, "inputs")
        cp(source, input)
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        for (key, value) in (("NSplitSize", 2), ("NStore", 1), ("NSRCG", 0),
                             ("NSROptItrStep", 2), ("NSROptItrSmp", 1),
                             ("NVMCWarmUp", 3), ("NVMCSample", samples))
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text)
        output_dir = joinpath(dir, "native")
        result = run_para_opt_from_namelist(joinpath(input, "namelist.def");
            nsteps=2, mode, output_dir)
        @test result.status == 0
        @test length(result.zvo_first_n) == (rank == 0 ? 2 : 0)
        srinfo = joinpath(output_dir, "zvo_SRinfo.dat")
        @test isfile(srinfo) == (rank == 0)
        rank == 0 || return
        rows = readlines(srinfo)
        @test length(rows) == 3
        @test all(row -> length(split(row)) == 8, rows)

        numbers(path) = parse.(Float64, split(read(path, String)))
        for (table, file) in (("out", "zvo_out.dat"), ("var", "zvo_var.dat"), ("opt", "zqp_opt.dat"))
            ref = joinpath(@__DIR__, "reference", "mvmc150", "$(model)_$(samples)_$(mode)_$table.dat")
            actual = numbers(joinpath(output_dir, file))
            expected = numbers(ref)
            @test length(actual) == length(expected)
            @test maximum(abs, actual - expected) <= 1e-8
        end
    end
end

# C mVMC v1.5.0 (fbe4d1da), four ranks, three translations. One rank
# receives no QP, but all ranks must follow the same Markov chain.
function compare_split_fsz(real_mode, rank)
    mktempdir() do dir
        source = joinpath(@__DIR__, "..", "integration", "reference", "hubbard_chain_fsz", "inputs")
        input = joinpath(dir, "inputs")
        cp(source, input)
        list = joinpath(input, "namelist.def")
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        for (key, value) in (("NMPTrans", 3), ("NSplitSize", 4), ("NStore", Int(real_mode)),
                             ("NExUpdatePath", 1), ("NSROptItrStep", 2), ("NSROptItrSmp", 1),
                             ("NVMCWarmUp", 4), ("NVMCSample", 24))
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text)
        for name in ("orbitalidx.def", "orbitalidxpara.def")
            path = joinpath(input, name)
            write(path, replace(read(path, String), r"(?m)^ComplexType\s+\d+" =>
                                "ComplexType $(Int(!real_mode))"))
        end
        open(joinpath(input, "qptransidx.def"), "w") do io
            println(io, "====\nNQPTrans 3\n====\n====\n====\n0 0.6\n1 0.3\n2 0.1")
            for q in 0:2, site in 0:5
                println(io, "$q $site $(mod(site+q, 6)) 1")
            end
        end
        output_dir = joinpath(dir, "out")
        opt = run_para_opt_from_namelist(list; nsteps=2, mode=:fsz, initial_def=:none, output_dir)
        @test opt.status == 0
        expected = real_mode ?
            [7.040761630250678, 6.032317614338191, 4.833279674586597] :
            [7.630937608520135, 5.156601571523357, 8.443269224750447]
        initial = joinpath(output_dir, "zqp_opt.dat")
        checkpoint = MPI.bcast(rank == 0 ? read(initial) : nothing, 0, MPI.COMM_WORLD)
        if rank == 0
            energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
            @test energies ≈ expected[1:2] atol=1e-8
        else
            write(initial, checkpoint)
        end
        write(para, replace(text, r"(?m)^NVMCCalMode\s+0" => "NVMCCalMode 1"))
        phys = run_phys_cal_from_namelist(list; opt_para=initial, mode=:fsz, output_dir)
        @test phys.status == 0
        if rank == 0
            values = parse.(Float64, split(read(joinpath(output_dir, "zvo_out_001.dat"), String)))
            @test values[1] ≈ expected[3] atol=1e-8
            @test values[2] ≈ (real_mode ? 0.0 : -0.28154988573915785) atol=1e-8
        end
    end
end

# C v1.5.0 OptTrans_HubbardChain with a nonzero second translation weight.
# The real cases leave two ranks empty. The complex cases combine OptTrans
# with spin projection or three signed translations on four ranks.
function compare_split_opttrans(complex_mode, rank; fsz=false)
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        model = fsz ? "hubbard_chain_fsz" : "hubbard_chain_real"
        cp(joinpath(@__DIR__, "..", "integration", "reference", model, "inputs"), input)
        list = joinpath(input, "namelist.def")
        open(io -> println(io, "\nOptTrans qpopttrans.def"), list, "a")
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        nmp = fsz && complex_mode ? 3 : 1
        settings = [("NSplitSize", 4), ("NSROptItrStep", 3), ("NSROptItrSmp", 1),
                    ("NVMCSample", 31), ("NMPTrans", fsz ? -nmp : nmp),
                    ("NStore", Int(!(fsz && complex_mode)))]
        if !fsz
            push!(settings, ("NSPGaussLeg", complex_mode ? 8 : 1))
            text = replace(text, r"DSROptRedCut +\S+" => "DSROptRedCut 1e-3",
                           r"DSROptStepDt +\S+" => "DSROptStepDt 0.03")
        end
        for (key, value) in settings
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text)
        for file in (fsz ? ("orbitalidx.def", "orbitalidxpara.def") : ("orbitalidx.def",))
            orbital = joinpath(input, file)
            write(orbital, replace(read(orbital, String), r"(?m)^ComplexType\s+\d+" =>
                                  "ComplexType $(Int(complex_mode))"))
        end
        for (file, key, count) in (("qptransidx.def", "NQPTrans", nmp),
                                   ("qpopttrans.def", "NQPOptTrans", 2))
            open(joinpath(input, file), "w") do io
                println(io, "====\n$key $count\n====\n====\n====\n0 1.0")
                count == 2 && println(io, "1 0.35")
                count == 3 && println(io, "1 0.4\n2 0.1")
                for q in 0:count-1, site in 0:5
                    phase = count == 3 && site+q >= 6 ? -1 : 1
                    println(io, "$q $site $(mod(site+q, 6)) $phase")
                end
            end
        end
        output_dir = joinpath(dir, "out")
        mode = fsz ? :fsz : (complex_mode ? :cmp : :real)
        # C v1.5.0 energies, updated second translation weight and restart energy.
        expected, weight, energy = if fsz && complex_mode
            ([6.590630352674381, 5.774483503868763, 4.895811287990066],
             0.35441322683686666, 4.687240319372022 - 0.05598072380056151im)
        elseif fsz
            ([4.824280205607898, 5.508394200480105, 4.300378418089016],
             0.3360983228990091, 4.511817720822753)
        elseif complex_mode
            ([8.09671263103661, 5.806275910458194, 3.444617799528489],
             0.37707891732764487, 0.9085775519419831 + 0.24370784923466451im)
        else
            ([7.226734987257881, 3.921536601736008, -0.22378683230804683],
             0.3657864835648336, 1.8674772351973559)
        end
        opt = run_para_opt_from_namelist(list; nsteps=3, mode, initial_def=:none, output_dir, opt_trans=true)
        @test opt.status == 0
        initial = joinpath(output_dir, "zqp_opt.dat")
        checkpoint = MPI.bcast(rank == 0 ? read(initial) : nothing, 0, MPI.COMM_WORLD)
        if rank == 0
            energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
            @test energies ≈ expected atol=1e-8
            values = parse.(Float64, split(String(checkpoint)))
            @test length(values) == (fsz ? 273 : 69)
            @test values[end-2] ≈ weight atol=1e-8
        else
            write(initial, checkpoint)
        end
        write(para, replace(text, r"(?m)^NVMCCalMode\s+0" => "NVMCCalMode 1"))
        phys = run_phys_cal_from_namelist(list; opt_para=initial, mode, output_dir, opt_trans=true)
        @test phys.status == 0
        if rank == 0
            values = parse.(Float64, split(read(joinpath(output_dir, "zvo_out_001.dat"), String)))
            @test complex(values[1], values[2]) ≈ energy atol=1e-8
        end
        if !fsz && !complex_mode
            write(para, replace(read(para, String), r"(?m)^NLanczosMode\s+0" =>
                                "NLanczosMode 2\nNLanczosSupportMode 1"))
            ls = run_phys_cal_from_namelist(list; opt_para=initial, mode, output_dir, opt_trans=true)
            @test ls.status == 0
            if rank == 0
                row = read(joinpath(output_dir, "zvo_ls_out_001.dat"), String)
                @test parse.(Float64, split(row)) ≈
                      [-3.4397130511722973, 0.9095255697195634, -0.11461501959908223] atol=1e-8
            end
        end
    end
end

# C v1.5.0, Hubbard chain with spin-flip hopping. Check repeated bins,
# empty rank slices and the support statistics of two independent chains.
function compare_split_fsz_lanczos(rank, split_size, samples, energies)
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "..", "integration", "reference", "hubbard_chain_fsz", "inputs"), input)
        para = joinpath(input, "modpara.def")
        text = read(para, String)
        for (key, value) in (("NLanczosMode", 1), ("NVMCCalMode", 1), ("NSplitSize", split_size),
                             ("NVMCSample", samples), ("NDataQtySmp", length(energies)))
            text = replace(text, Regex("(?m)^$key[ \\t]+\\S+") => "$key $value")
        end
        write(para, text * "\nNLanczosSupportMode 1\n")
        output_dir = joinpath(dir, "native")
        path = joinpath(dir, "samples.dat")
        result = withenv("MVMC_LANCZOS_ORACLE_DUMP" => path) do
            run_phys_cal_from_namelist(joinpath(input, "namelist.def");
                mode=:fsz, opt_para=joinpath(input, "initial.def"), output_dir)
        end
        @test result.status == 0
        rows = readlines(path * ".rank" * lpad(string(rank), 4, '0'))
        lo, hi = MVMCOptimizers.split_loop(samples, rank % split_size, split_size)
        @test [parse(Int, split(row)[2]) for row in rows] == collect(lo:(hi-1))
        if split_size == 2 && samples == 101
            # Parent rank 3 owns the last sample of the second chain.
            # The first chain has the same sample indices and keeps them all.
            function selected(out)
                run_phys_cal_from_namelist(joinpath(input, "namelist.def");
                    mode=:fsz, opt_para=joinpath(input, "initial.def"),
                    output_dir=joinpath(dir, out))
            end
            withenv("MVMC_LANCZOS_TEST_NONFINITE_SAMPLE"=>"100",
                    "MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK"=>"3",
                    "MVMC_LANCZOS_ORACLE_DUMP"=>path) do
                @test selected("filtered").status == 0
                kept = readlines(path * ".rank" * lpad(string(rank), 4, '0'))
                @test kept == (rank == 3 ? rows[1:end-1] : rows)
                if rank == 0
                    file = joinpath(dir, "filtered", "zvo_ls_support_001.dat")
                    @test parse(Float64, first(split(last(readlines(file))))) == 201
                end
            end
            withenv("MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK"=>(rank == 3 ? "4" : nothing)) do
                @test_throws (rank == 3 ? "parent communicator rank" : "another rank") selected("bad")
            end
        end
        rank == 0 || return
        for (bin, expected) in enumerate(energies)
            suffix = lpad(string(bin), 3, '0') * ".dat"
            energy = read(joinpath(output_dir, "zvo_ls_out_" * suffix), String)
            @test parse(Float64, first(split(energy))) ≈ expected atol=1e-8
            support = last(readlines(joinpath(output_dir, "zvo_ls_support_" * suffix)))
            fields = parse.(Float64, split(support))
            @test fields[1] == samples * (4 ÷ split_size)
            if split_size == 2
                @test fields[2] == 16
                @test fields[12] ≈ 0.1613790354784061 atol=1e-8
            end
        end
    end
end

function check_backflow_rebuild(rank)
    mktempdir() do dir
        (; input, list, initial) = prepare_backflow(dir, "real", 1)
        file = joinpath(input, "modpara.def")
        write(file, replace(read(file, String), r"NSplitSize +1"=>"NSplitSize 2"))
        shared = MPI.bcast(dir, 0, MPI.COMM_WORLD)
        dump = joinpath(shared, "sampler")
        rank == 0 && mkdir(dump * ".rank1")
        withenv("MVMC_BF_SAMPLER_REBUILD_CHECK" => (rank == 0 ? dump : nothing),
                "MVMC_BF_FORCE_CANONICAL_NONFSZ" => nothing) do
            # Rank 1 has no local projection, but its log still belongs
            # to the split chain. A failure there must reach both chains.
            result(out) = run_phys_cal_from_namelist(list; mode=:real, opt_para=initial,
                                                      output_dir=joinpath(dir, out))
            failure = rank == 1 ? "sampler.rank1" : "another rank"
            @test_throws failure result("bad")
            rank == 0 && rm(dump * ".rank1")
            @test result("good").status == 0
            line = split(last(readlines(dump * ".rank$rank")))
            fields = Dict(zip(line[1:2:end], line[2:2:end]))
            @test fields["world_rank"] == string(rank)
            @test fields["comm_rank"] == string(rank % 2)
            @test fields["qp_count"] == (iseven(rank) ? "1" : "0")
            @test parse(Int, fields["proposals"]) > 0
            @test parse(Float64, fields["max_accept_inv_reldiff"]) < 1e-8
            MPI.Barrier(MPI.COMM_WORLD)
        end
        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ"=>"1",
                "MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE"=>"1") do
            # The split leader checks one chain. Both ranks, including the
            # empty projection slice, contribute to the reference counts.
            log = joinpath(dir, "audit")
            result = open(log, "w") do io
                redirect_stderr(io) do
                    run_phys_cal_from_namelist(list; mode=:real, opt_para=initial,
                                                output_dir=joinpath(dir, "retry"))
                end
            end
            @test result.status == 0
            lines = filter(l -> startswith(l, "BF multi-QP"), readlines(log))
            if iseven(rank)
                @test endswith(only(lines), "injected:2 failures:0")
                @test all(m -> iseven(parse(Int, m[1])), eachmatch(r":(\d+)", only(lines)))
            else
                @test isempty(lines)
            end
        end
        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ"=>"1") do
            measure(out) = run_phys_cal_from_namelist(list; mode=:real, opt_para=initial,
                                                       output_dir=joinpath(dir, out))
            withenv("MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE"=>(rank == 1 ? "real1" : nothing)) do
                error_text = rank == 1 ? "canonical Green evaluation failed" : "another rank"
                @test_throws error_text measure("green-failure")
            end
            withenv("MVMC_BF_CANONICAL_PF_INJECT_ZERO"=>"0") do
                @test measure("green-zero").status == 0
            end
        end
    end
end

function check_split_gc_lanczos(rank)
    src = joinpath(@__DIR__, "..", "integration", "reference", "mvmc150", "gc", "PLFirstLanczos")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(src, "inputs"), input)
        list = joinpath(input, "namelist.def")
        opt_para = joinpath(input, "initial.def")
        para = joinpath(input, "modpara.def")
        text = replace(read(para, String), r"NVMCSample +\d+" => "NVMCSample 256")
        for split in (1, 2, 4)
            write(para, replace(text, r"NSplitSize +1" => "NSplitSize $split"))
            # The root selects the fault. Rank one belongs to a separate
            # chain for NSplitSize=1 and is a nonleader in both other cases.
            for (fault, msg) in (("nonfinite:rank=1", "stage=coefficient-initial chain=$(1÷split)"),
                                 ("allocation:rank=1", "allocation failure"))
                withenv("MVMC_GC_LANCZOS_TEST_FAULT" => rank == 0 ? fault : "ignored") do
                    @test_throws msg run_phys_cal_from_namelist(
                        list; mode=:cmp, opt_para, output_dir=joinpath(dir, "failed"),
                    )
                end
            end
        end
        withenv("MVMC_GC_LANCZOS_TEST_SUMMARY"=>"1") do
            result = run_phys_cal_from_namelist(
                list; mode=:cmp, opt_para, output_dir=joinpath(dir, "success"),
            )
            @test result.status == 0
        end
    end
end

function check_split_gc_failures(rank)
    root = joinpath(@__DIR__, "..", "integration", "reference", "mvmc150", "gc")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "MomentumProjection", "inputs"), input)
        list = joinpath(input, "namelist.def")
        initial = joinpath(input, "initial.def")
        para = joinpath(input, "modpara.def")
        write(list, replace(read(list, String), r"(?m)^ *AnomalousG.*\n" => ""))
        text = replace(read(para, String), r"NSplitSize +1" => "NSplitSize 2",
                       r"NVMCSample +\d+" => "NVMCSample 16", r"NVMCWarmUp +\d+" => "NVMCWarmUp 8")
        # Each leader fails before the visit broadcast. Every peer must
        # leave both the measurement and optimization collectives.
        msg = iseven(rank) ? "nonzero grand canonical configuration" : "another rank"
        write(para, text, "NGCInitNelec 0\n")
        @test_throws msg run_phys_cal_from_namelist(
            list; mode=:cmp, opt_para=initial, output_dir=joinpath(dir, "phys"),
        )
        write(para, text, "NVMCCalMode 0\nNGCInitNelec 0\n")
        @test_throws msg run_para_opt_from_namelist(
            list; mode=:cmp, initial_def=initial, output_dir=joinpath(dir, "opt"), nsteps=1,
        )

        # Only rank one in the first split requests an invalid dump path.
        # The second split must hear about it before reducing observables.
        write(para, text)
        dump = rank == 1 ? joinpath(dir, "missing-dir", "state") : nothing
        withenv("MVMC_GC_STATE_DUMP" => dump) do
            failure = rank == 1 ? "missing-dir" : "another rank"
            @test_throws failure run_phys_cal_from_namelist(
                list; mode=:cmp, opt_para=initial, output_dir=joinpath(dir, "dump"),
            )
        end
    end
end

# Four ranks share one chain, so its measurements and updates must match
# the single-chain C fixtures, including the normalization of N and N².
function compare_split_gc(rank)
    root = joinpath(@__DIR__, "..", "integration", "reference", "mvmc150", "gc", "APBC_chain")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "inputs"), input)
        list = joinpath(input, "namelist.def")
        initial = joinpath(input, "initial.def")
        para = joinpath(input, "modpara.def")
        text = replace(read(para, String), r"NSplitSize +1"=>"NSplitSize 4") * "\nreweight 1\n"
        write(para, text)
        phys = joinpath(dir, "phys")
        opt = joinpath(dir, "opt")
        audit, spin, samples, sr = (joinpath(dir, f) for f in ("audit", "spin", "samples", "sr"))
        # The selected rank must see the original visit number even though
        # the normal estimator can coalesce all repeated occupations.
        withenv("MVMC_GC_FAULT_MEASURE" => (rank == 2 ? "zero_ip:502:rank=2" : nothing)) do
            failure = rank == 2 ? "measurement rank:2 sample:502" : "another rank"
            @test_throws failure run_phys_cal_from_namelist(
                list; mode=:fsz, opt_para=initial, output_dir=joinpath(dir, "fault"))
        end
        withenv("MVMC_GC_INPUT_AUDIT" => (rank == 0 ? audit : nothing),
                "MVMC_GC_SPIN_QP_DUMP" => (rank == 0 ? spin : nothing),
                "MVMC_GC_STATE_DUMP" => (rank == 1 ? nothing : samples),
                "MVMC_GC_STATE_AMPLITUDE" => (rank == 2 ? "1" : "0")) do
            @test run_phys_cal_from_namelist(list; mode=:fsz, opt_para=initial, output_dir=phys).status == 0
        end
        @test isfile(audit) == isfile(spin) == (rank == 0)
        path = samples * ".rank$rank"
        @test isfile(path) == (rank != 1)
        if rank != 1
            rows = readlines(path)
            @test length(rows) == 1001
            @test count(contains(" | LOGIP "), rows) == (rank == 2 ? 1000 : 0)
        end
        write(para, replace(text, r"NVMCCalMode +1"=>"NVMCCalMode 0",
            r"NSROptItrStep +\d+"=>"NSROptItrStep 3", r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
            r"DSROptStepDt +[^\n]+"=>"DSROptStepDt 0.002"))
        withenv("MVMC_GC_SR_DUMP" => (rank == 0 ? sr : nothing)) do
            @test run_para_opt_from_namelist(list; mode=:fsz, initial_def=initial, output_dir=opt, nsteps=3).status == 0
        end
        @test isfile(sr) == (rank == 0)
        rank == 0 || return
        @test count(startswith("STEP "), readlines(sr)) == 3
        numbers(path) = parse.(Float64, split(read(path, String)))
        for f in readdir(joinpath(root, "expected"))
            @test numbers(joinpath(phys, f)) ≈ numbers(joinpath(root, "expected", f)) atol=1e-9 rtol=0
        end
        for (file, ref) in (("zvo_gc.dat", "gc.dat"), ("zqp_opt.dat", "opt.dat"))
            @test numbers(joinpath(opt, file)) ≈ numbers(joinpath(root, "sr", ref)) atol=1e-9 rtol=0
        end
    end
end

# A single projected chain on four ranks, compared with C 1.5.0.
function compare_projected_sr(rank)
    mktempdir() do dir
        input = joinpath(dir, "input")
        cp(joinpath(@__DIR__, "..", "integration", "reference", "hubbard_chain_real", "inputs"), input)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), r"Ncond +[0-9]+" => "Ncond 4",
            r"NExUpdatePath +[0-9]+" => "NExUpdatePath 5",
            r"NSplitSize +[0-9]+" => "NSplitSize 4",
            r"NSROptItrStep +[0-9]+" => "NSROptItrStep 3",
            r"NSROptItrSmp +[0-9]+" => "NSROptItrSmp 1"))
        output_dir = joinpath(dir, "native")
        result = run_para_opt_from_namelist(joinpath(input, "namelist.def"); mode=:real,
            nsteps=3, initial_def=joinpath(input, "initial.def"), output_dir)
        @test result.status == 0
        if rank == 0
            energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
            @test energies ≈ [0.16417273641724406, 0.08057614765743792, 0.03209239440616199] atol=1e-9 rtol=0
            row = split(readlines(joinpath(output_dir, "zvo_time_001.dat"))[2])
            @test row[5:7] == ["344", "316", "0"]
        end
    end
end

function check_nbody_oracle(rank)
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        open(io -> println(io, "NBodyG ng.def"), list, "a")
        write(joinpath(input, "ng.def"), "=====\nNNBodyG 1\n=====\n=====\n=====\n1 0 0 0 0\n")
        params = joinpath(input, "modpara.def")
        text = replace(read(params, String), r"NSplitSize +1" => "NSplitSize 2")
        base = joinpath(dir, "oracle")
        solve() = run_phys_cal_from_namelist(list; mode, opt_para=initial,
                                             output_dir=joinpath(dir, "phys"))
        write(params, replace(text, "NVMCSample 256" => "NVMCSample 8"))
        withenv("MVMC_BF_NBODY_STATE_CHECK" => "1",
                "MVMC_BF_NBODY_INJECT_STAGE" => (rank == 0 ? "workspace" : nothing),
                "MVMC_BF_NBODY_INJECT_TERM" => (rank == 0 ? "0" : nothing)) do
            @test_throws (rank == 0 ? "injected" : "another rank") solve()
        end
        dispatch = joinpath(dir, "dispatch")
        withenv("MVMC_BF_FSZ_NBODY_DISPATCH_DUMP" => joinpath(dir, "missing", "dispatch")) do
            @test_throws (rank == 0 ? "missing" : "another rank") solve()
        end
        withenv("MVMC_BF_FSZ_NBODY_DISPATCH_DUMP" => dispatch, "MVMC_BF_NBODY_STATE_CHECK" => "1") do
            @test solve().status == 0
        end
        @test isfile(dispatch) == (rank == 0)
        if rank == 0
            @test "stale_base_rejections 3" in readlines(dispatch)
        end
        for count in (1, 5)
            write(params, replace(text, "NVMCSample 256" => "NVMCSample $count"))
            if count == 1
                broken = rank == 1 ? joinpath(dir, "missing", "oracle") : base
                withenv("MVMC_BF_NBODY_ORACLE_DUMP" => broken) do
                    @test_throws (rank == 1 ? "missing" : "another rank") solve()
                end
            end
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => base) do
                @test solve().status == 0
            end
            @test !isfile(base)
            records = readlines(base * ".rank" * lpad(rank, 4, '0'))
            lo, hi = MVMCOptimizers.split_loop(count, rank % 2, 2)
            @test [parse(Int, split(r)[2]) for r in records] == collect(lo:hi-1)
        end
    end
end

function check_packed_sr(rank)
    M = MVMCOptimizers
    ctx = M.build_parallel_context(1)
    for complex_mode in (false, true), nsrcg in (false, true)
        state = M.VMCOptimizationState(2, 1, 0, 102, 1, 1, complex_mode, false)
        state.energy.wc = 4.0
        sr = state.sr_opt
        oo = complex_mode ? sr.sr_opt_oo : sr.sr_opt_oo_real
        ho = complex_mode ? sr.sr_opt_ho : sr.sr_opt_ho_real
        n = length(ho)
        active = nsrcg ? 2n : n*n
        # Cancellation makes the result sensitive to collective message size.
        v = (1e16, 1.0, -1e16, 1.0)[rank+1]
        fill!(oo, rank + 17)
        fill!(ho, complex_mode ? complex(v, -v) : v)
        oo[1:active] .= first(ho)
        expected = vcat(view(oo, 1:active), ho)
        MPI.Allreduce!(expected, +, ctx.comm0)
        expected .*= 0.25
        if complex_mode
            M.weight_average_sr_opt!(ctx, state; nsrcg)
        else
            M.weight_average_sr_opt_real!(ctx, state; nsrcg)
        end
        @test oo[1:active] == expected[1:active]
        @test ho == expected[active+1:end]
        @test all(==(rank + 17), view(oo, active+1:length(oo)))
    end
end

MPI.Init()
try
    rank = MPI.Comm_rank(MPI.COMM_WORLD)
    @assert MPI.Comm_size(MPI.COMM_WORLD) == 4
    @testset "Packed OO and HO reduction" begin
        check_packed_sr(rank)
    end
    @testset "Per-rank N-body trace and collective I/O failure" begin
        check_nbody_oracle(rank)
    end
    @testset "Sample order within a split chain" begin
        M = MVMCOptimizers
        ctx = M.build_parallel_context(4)
        visits = [UInt64(5)=>1.0, UInt64(6)=>0.25, UInt64(5)=>4.0, UInt64(5)=>0.0, UInt64(6)=>1.0]
        for count in (2, 5)
            local_samples = M.local_visits(rank == 0 ? visits[1:count] : empty(visits), ctx)
            first_sample, last_sample = M.split_loop(count, rank, 4)
            @test local_samples == visits[first_sample+1:last_sample]
        end
    end
    @testset "Collective initial sample validation" begin
        check_initial_vote(rank)
    end
    @testset "Blocked pair spin flips with empty slices" begin
        check_weighted_block(rank)
    end
    @testset "BackFlow profile across both chains" begin
        check_backflow_rebuild(rank)
        M = MVMCOptimizers
        ctx = M.build_parallel_context(2)
        # Pfaffian faults select a world rank and only its chain retries
        # sampling. Inverse faults select a local rank in each chain.
        withenv("MVMC_BF_FSZ_PF_UPDATE_INJECT_STATUS"=>"2",
                "MVMC_BF_FSZ_PF_UPDATE_INJECT_RANK"=>"3",
                "MVMC_BF_FSZ_INV_UPDATE_INJECT_STAGE"=>"4",
                "MVMC_BF_FSZ_INV_UPDATE_INJECT_RANK"=>"1") do
            opts = M.bf_fsz_check_options(ctx)
            @test opts.force_pf == (rank == 3)
            @test opts.force_sample_pf == (rank >= 2)
            @test opts.force_inverse
        end
        withenv("MVMC_BF_FSZ_INV_UPDATE_INJECT_STAGE"=>"1",
                "MVMC_BF_FSZ_INV_UPDATE_INJECT_RANK"=>"2") do
            @test M.bf_fsz_check_options(ctx) === nothing
        end
        withenv("MVMC_BF_FSZ_INV_GEMM_CHECK" => (rank == 0 ? "1" : "0"),
                "MVMC_BF_FSZ_INV_DETAIL_PROFILE" => (rank == 0 ? "1" : "0")) do
            timer = M.profile_bf_timer(M.CTimer(true), (; bf_params=[1.0]), ctx)
            inv = timer.profile.inverse
            inv.calls = rank + 1
            inv.difference = 1e-14 * (rank + 1)
            inv.seconds[4] = rank + 1
            M.reduce_bf_profile!(timer.profile, ctx)
            @test inv.calls == 10 && inv.difference == 4e-14
            @test inv.seconds[4] == rank + 1 && inv.max_seconds[4] == 4.0
        end
        withenv("MVMC_BF_PROFILE" => (rank == 0 ? "1" : "0")) do
            timer = M.profile_bf_timer(M.CTimer(true), (; bf_params=[1.0]), ctx)
            p = timer.profile
            @test p !== nothing
            p.counters[940] += rank + 1
            p.materialized[3] = rank + 1
            p.inverse.checks .= (rank + 1, 4 - rank, rank * 2)
            M.bf_record_sizes!(p.sample, rank, rank + 1, 4)
            M.reduce_bf_profile!(p, ctx)
            @test p.counters[940] == 10
            @test p.materialized[3] == 10
            @test p.inverse.checks == [4.0, 4.0, 6.0]
            @test p.sample.changed[1:4] == ones(Int, 4)
            @test p.sample.affected[2:5] == ones(Int, 4)
            @test p.sample.ratios == [0, 0, 0, 1, 1, 1, 0, 1]
            @test (p.sample.changed_sum, p.sample.affected_sum) == (6, 10)
            @test (p.sample.changed_max, p.sample.affected_max) == (3, 4)
            @test iszero(p.green.changed)
        end
    end
    @testset "Projected split SR" begin
        compare_projected_sr(rank)
    end
    @testset "Grand canonical split and reweighting" begin
        check_split_gc_lanczos(rank)
        check_split_gc_failures(rank)
        compare_split_gc(rank)
    end
    @testset "FSZ split Lanczos" begin
        compare_split_fsz_lanczos(rank, 4, 31, [-3.989670398289592, -3.967935518508868])
        compare_split_fsz_lanczos(rank, 4, 2, [-4.592756456640235])
        compare_split_fsz_lanczos(rank, 2, 101, [-3.993012826199995])
    end
    @testset "OptTrans split SR and restart" begin
        compare_split_opttrans(false, rank)
        compare_split_opttrans(true, rank)
        compare_split_opttrans(false, rank; fsz=true)
        compare_split_opttrans(true, rank; fsz=true)
    end
    @testset "FSZ split with an empty projection slice" begin
        compare_split_fsz(true, rank)
        compare_split_fsz(false, rank)
    end
    @testset "C mVMC 1.5.0 direct SR with NSplitSize=2 and NStore=1" begin
        for (model, mode, samples) in (("hubbard", :real, 5), ("hubbard", :cmp, 5),
                                       ("heisenberg", :fsz, 5), ("hubbard", :cmp, 1))
            compare_split_sr(model, mode, samples, rank)
        end
    end
catch err
    @error "MPI direct SR comparison failed" exception=(err, catch_backtrace())
    MPI.Abort(MPI.COMM_WORLD, 1)
    rethrow()
end
