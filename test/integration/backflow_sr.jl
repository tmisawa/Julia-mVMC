@testset "BackFlow SR in sampled particle order for $name" for name in ("real", "cmp", "mom")
    M = MVMCOptimizers
    mktempdir() do dir
        (; list, initial) = prepare_backflow(dir, name, 0)
        data = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(data, initial)
        MVMCExpertModeParsers.init_qp_weight!(data)
        L = data.modpara.nsite
        m = data.modpara.nelec = L÷2
        nq = length(data.qp_weights.qp_full_weight)
        legacy = name != "mom"
        data.modpara.reweight = 1
        function setup(path)
            slater_matrix = (; slater_elm=zeros(ComplexF64, nq*(2L)^2))
            state = (; slater_matrix, electron_config=(;counter=zeros(Int, 6)))
            return M.GrandCanonicalCache(UInt64, data, state; bf_path=path)
        end
        clean = setup(:canonical)
        cache = setup(legacy ? :legacy : :canonical)
        work = M.BFPairSR(cache, legacy)
        nproj = length(work.counts)
        g = similar(work.gradient)
        matrix, vt = similar(cache.matrix), zeros(ComplexF64, 2L)
        o = zeros(ComplexF64, 2*(1+nproj+length(g)))
        state = (; sr_opt=(; sr_opt_o=o))
        ref = similar(o)
        # Compare with independent sorted configurations after changing both
        # particle labels and occupations. Include empty and double sites.
        masks = [UInt64(k) for k in 0:(1 << 2L)-1 if count_ones(k) == 2m &&
                 count_ones(k >> L) == m]
        checked = 0
        for mask in masks[2:11:end]
            amp = M.gc_amplitude!(clean, mask)
            abs(first(amp)) > 1e-9 || continue
            expected = M.gc_local_energy(clean, mask, amp)
            M.bf_gradient!(ref, clean, mask, first(amp), g, matrix, vt; legacy_sr=legacy)
            labels = [i for i in 0:2L-1 if M.fock_occupied(mask, i)]
            labels[1], labels[m] = labels[m], labels[1]
            logamp = log(abs(first(amp))) + last(amp)
            visit = M.SectorVisit(mask, labels, logamp - 0.125)
            result = M.bf_pair_measure!(cache, state, visit, work, M.get_all_complex_flag(data))
            result === nothing && continue
            energy, weight = result
            @test energy ≈ expected rtol=5e-11 atol=1e-11
            @test weight ≈ exp(0.25) rtol=5e-11
            @test o ≈ ref rtol=5e-11 atol=1e-11
            @test work.positions[labels .+ 1] == 1:2m
            @test sum(work.pf .* M.gc_weights(cache)) ≈ -first(amp) rtol=5e-11
            @test M.gc_amplitude!(cache, mask)[1] ≈ first(amp) rtol=5e-11 atol=1e-11
            checked += 1
        end
        @test checked >= 20
        # An isolated zero component must permit a fallback to cofactors.
        fill!(cache.backflow.orbitals, 0)
        fill!(cache.backflow.previous, -1)
        labels = [i for i in 0:2L-1 if M.fock_occupied(first(masks), i)]
        visit = M.SectorVisit(first(masks), labels, 0.0)
        @test M.bf_pair_measure!(cache, state, visit, work, M.get_all_complex_flag(data)) === nothing
    end
end

@testset "Legacy BackFlow uses BFRange slots in the reverse contribution" begin
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "cmp", 0)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NVMCSample +\d+" => "NVMCSample 18", r"NStore +\d+" => "NStore 0",
            r"RndSeed +\d+" => "RndSeed 61"))
        # Each site still has the same center and neighbors, but the center
        # is in a different slot. This affects the legacy derivative only.
        file = joinpath(input, "rangebf.def")
        rows = readlines(file)
        for i in 0:5
            ids = (11:13) .+ 3i
            rows[ids] = circshift(rows[ids], i)
        end
        write(file, join(rows, "\n") * "\n")
        output_dir = joinpath(dir, "julia")
        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ"=>nothing) do
            run_para_opt_from_namelist(list; mode, nsteps=3, initial_def=initial, output_dir)
            last_energy(path) = parse.(Float64, split(last(readlines(path)))[1:2])
            energy = last_energy(joinpath(output_dir, "zvo_out.dat"))
            # Serial C 1.5.0 run with the reordered range file.
            @test energy ≈ [-4.046643079909357, -0.04025229576914949] rtol=1e-9
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para=initial)
                @test energy ≈ last_energy(joinpath(input, "output", "zvo_out_001.dat")) rtol=1e-9
            end
        end
    end
end

@testset "Ordered general-orbital BackFlow SR and reduced two-body terms" begin
    M = MVMCOptimizers
    mktempdir() do dir
        (; input, list, initial) = prepare_backflow(dir, "fsz", 0)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NMPTrans -1" => "NMPTrans -2"))
        trans = joinpath(input, "qptransidx.def")
        write(trans, replace(read(trans, String), r"(?m)^ *1 +5 +0 +1 *$" => "1 5 0 -1"))
        d = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(d, initial)
        MVMCExpertModeParsers.init_qp_weight!(d)
        L = d.modpara.nsite
        d.modpara.nelec = L÷2
        function setup(path, threshold=32)
            slater_matrix = (; slater_elm=zeros(ComplexF64, 2*(2L)^2))
            state = (; slater_matrix, electron_config=(;counter=zeros(Int, 6)))
            bf_checks = path === :fsz ? M.BFCheckOptions(check_green=true, multi_move=true,
                c2_state=true, c2_buffer=true) : nothing
            return M.GrandCanonicalCache(UInt64, d, state; bf_path=path, kfull=threshold, bf_checks)
        end
        direct = setup(:canonical)
        masks = [UInt64(k) for k in 0:(1 << 2L)-1 if count_ones(k) == L]
        for threshold in (1, 32)
            cache = setup(:fsz, threshold)
            work = M.BFFSZSR(cache)
            g = similar(work.gradient)
            o = zeros(ComplexF64, 2*(1+length(work.counts)+length(g)))
            state = (; sr_opt=(; sr_opt_o=o))
            ref = similar(o)
            matrix, vt = similar(cache.matrix), zeros(ComplexF64, 2L)
            checked = 0
            for mask in masks[34:39:end]
                amp = M.gc_amplitude!(direct, mask)
                abs(first(amp)) > 1e-8 || continue
                labels = [i for i in 0:2L-1 if M.fock_occupied(mask, i)]
                labels[1], labels[end] = labels[end], labels[1]
                visit = M.SectorVisit(mask, labels, 0.0)
                result = M.bf_fsz_measure!(cache, state, visit, work)
                result === nothing && continue
                e, weight = result
                @test weight == 1
                @test e ≈ M.gc_local_energy(direct, mask, amp) rtol=1e-10 atol=1e-11
                M.bf_gradient!(ref, direct, mask, first(amp), g, matrix, vt)
                @test o ≈ ref rtol=1e-10 atol=1e-11
                u = cache.backflow.updates
                ip = sum(u.pf .* M.gc_weights(cache))
                @test ip ≈ -first(amp) rtol=1e-10 atol=1e-11
                if checked == 0
                    # All coincidences of the four indices, including the
                    # negative one-hop contraction and two disjoint moves.
                    vacant = [i for i in 0:2L-1 if !M.fock_occupied(mask, i)]
                    sites = [labels[1], labels[2], vacant[1], vacant[2]] .+ 1
                    before = copy(u.inverse)
                    for i in sites, j in sites, k in sites, l in sites
                        ops = (i, -j, k, -l)
                        value = M.bf_fsz_sr_green!(work, cache, mask, ip, ops)
                        expected = M.gc_green(direct, mask, amp, ops)
                        @test value ≈ expected rtol=1e-10 atol=1e-11
                    end
                    @test u.inverse == before
                    @test u.labels == labels
                end
                checked += 1
            end
            @test checked >= 15
        end
    end
end
