@testset "A zero BackFlow component can have a nonzero projected weight" begin
    M = MVMCOptimizers
    mktempdir() do dir
        (; list, initial) = prepare_backflow(dir, "mom", 1)
        data = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(data, initial)
        MVMCExpertModeParsers.init_qp_weight!(data)
        data.modpara.nelec = 2
        L = data.modpara.nsite
        cache = M.bf_dump_cache(UInt64, data)
        b = cache.backflow
        # For sites 0,1 the first block consists entirely of ones.
        # Translation by one changes its last diagonal element to two.
        fill!(b.params, 0)
        b.params[1] = 1
        b.orbitals[1:2] .= (1, 2)
        fill!(b.index, 0)
        b.index[3,3] = 1
        fill!(b.sign, 1)
        for q in 1:2
            b.trans[q] .= mod.((0:L-1) .+ (q-1), L)
            fill!(b.phases[q], 1)
        end
        mask = UInt64(3 | (3 << L))
        psi, _ = M.gc_amplitude!(cache, mask)
        @test !iszero(psi)
        @test M.bf_singular_components(cache, mask)
        @test cache.zero_components[mask] == [true, false]
        @test !M.bf_full_inverse_ok!(cache, mask, [1,0,0,1])
        @test M.gc_amplitude!(cache, mask)[1] == psi
    end
end

@testset "BackFlow proposal and acceptance recovery reuse the same draw" begin
    for name in ("real", "cmp", "mom")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 24",
                                  r"NVMCWarmUp +\d+"=>"NVMCWarmUp 0"))
            function solve(failure)
                out = mktempdir(dir)
                cd(out) do
                    withenv("MVMC_BF_TEST_TRACE"=>"1", "MVMC_BF_TEST_FAILURE"=>failure) do
                        open("run.log", "w") do io
                            redirect_stderr(io) do
                                run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir=out)
                            end
                        end
                    end
                    return readlines("bf_transaction_trace.rank0.jsonl"),
                           read("zvo_out_001.dat"), read("run.log", String)
                end
            end
            trace, result, _ = solve("")
            @test length(trace) > 1
            @test startswith(first(trace), "{\"kind\":-1,")
            @test any(row -> occursin("\"accept\":1", row), trace)
            @test any(row -> occursin("\"accept\":0", row), trace[2:end])
            @test all(row -> occursin("\"slater\":[", row), trace)
            # Proposal recovery uses a full skew factorization. Its last
            # digits can differ from the legacy pairing-block determinant.
            # Require identical draws, decisions, labels and committed arrays.
            function same_step(a, b)
                pattern = r"\"log_candidate\":\"([^\"]+)\""
                value(row) = parse(Float64, only(match(pattern, row).captures))
                normalize(row) = replace(row, r"(\"(?:proposal|accept)_recovery\":)1"=>s"\g<1>0",
                                         pattern=>"")
                return normalize(a) == normalize(b) &&
                    isapprox(value(a), value(b); atol=2e-11, rtol=1e-10)
            end
            for (failure, expected) in (("proposal_nan,accept_pf,periodic", "proposal=1 accept=1 periodic=1"),
                                        ("accept_reject", "proposal=0 accept=1 periodic=0"))
                rows, rerun, log = solve(failure)
                @test occursin(expected, log)
                @test result == rerun
                @test length(rows) == length(trace)
                @test all(same_step(a,b) for (a,b) in zip(rows,trace))
                if failure == "accept_reject"
                    @test any(row -> occursin("\"accept_recovery\":1", row) &&
                                     occursin("\"accept\":0", row), rows)
                end
            end
            if name == "real"
                for (failure, error) in (("unknown", "invalid MVMC_BF_TEST_FAILURE"),
                                         ("proposal_negative", "invalid numerical arguments"),
                                         ("proposal,full_pf", "proposal full Pfaffian"),
                                         ("accept_lu,full_inverse", "accept full inverse"),
                                         ("periodic,full_inverse", "periodic full inverse"))
                    @test_throws error solve(failure)
                end
            end
        end
    end
end
