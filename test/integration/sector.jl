using Test
using MVMCOptimizers
using Random: MersenneTwister
import MVMCExpertModeParsers

@testset "Stored SR columns in projected sectors" begin
    M = MVMCOptimizers
    P = MVMCExpertModeParsers
    for mode in (:real, :cmp)
        input = joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs")
        d = P.parse_expert_mode_files(joinpath(input, "namelist.def"))
        M.read_opt_para_file!(d, joinpath(input, "initial.def"))
        d.modpara.nex_update_path = 4
        d.modpara.ncond = 4
        d.modpara.nelec = 2
        d.modpara.nmp_trans = 1
        P.init_qp_weight!(d)
        counts = M._parameter_count_breakdown(d)
        nq = length(d.qp_weights.qp_full_weight)
        complex_mode = M.get_all_complex_flag(d)
        state = M.VMCOptimizationState(6, 2, counts.n_proj, counts.n_para, nq, 1, complex_mode, false)
        M.update_slater_elm_fcmp!(d, state)
        cache = M.GrandCanonicalCache(UInt64, d, state)
        a, b = UInt64(3 + 64*12), UInt64(5 + 64*10)
        samples = [a=>1.0, b=>0.25, a=>4.0, b=>1.0, b=>0.0, a=>1.0]
        sr = state.sr_opt
        oo = complex_mode ? sr.sr_opt_oo : sr.sr_opt_oo_real
        ho = complex_mode ? sr.sr_opt_ho : sr.sr_opt_ho_real
        buffer = complex_mode ? sr.sr_opt_o_store : sr.sr_opt_o_store_real
        d.modpara.nstore_o = 0
        M.sampled_sr_moments!(cache, state, samples, zeros(2))
        expected = (copy(oo), copy(ho), state.energy.etot)
        d.modpara.nstore_o = 1
        M.sampled_sr_moments!(cache, state, samples, zeros(2))
        @test oo ≈ expected[1] rtol=1e-13
        @test ho ≈ expected[2] rtol=1e-13
        @test state.energy.etot == expected[3]
        @test state.energy.wc == 7.25
        columns = reshape(copy(buffer), :, length(samples))
        @test columns[1,:] == [1.0, 0.5, 2.0, 1.0, 0.0, 1.0]
        @test columns[:,1] == columns[:,6]
        @test columns[:,3] == 2columns[:,1]
        @test columns[:,4] == 2columns[:,2]
        @test iszero(columns[:,5])
        M.sampled_sr_moments!(cache, state, empty(samples), zeros(2))
        @test isempty(buffer) && iszero(oo) && iszero(ho)
        @test iszero(state.energy.wc)
    end
end

@testset "Incremental projected-sector proposals" begin
    M = MVMCOptimizers
    P = MVMCExpertModeParsers
    for mode in (:real, :cmp, :fsz, :fszr), path in (4, 5, 6)
        fsz = mode in (:fsz, :fszr)
        fsz && path == 6 && continue
        mktempdir() do dir
            input = joinpath(dir, "input")
            fixture = mode == :fszr ? :fsz : mode
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_$fixture", "inputs"), input)
            if mode == :fszr
                for file in ("orbitalidx.def", "orbitalidxpara.def", "gutzwilleridx.def", "jastrowidx.def")
                    f = joinpath(input, file)
                    write(f, replace(read(f, String), r"ComplexType +1"=>"ComplexType 0"))
                end
            end
            d = P.parse_expert_mode_files(joinpath(input,"namelist.def"))
            p = d.modpara
            p.nex_update_path, p.ncond, p.nelec = path, 4, 2
            p.nmp_trans, p.nsp_gauss_leg = 1, 1
            p.reweight = 1
            np = M._parameter_count_breakdown(d)
            values = zeros(6+3np.n_para)
            for i in 7:3:length(values)
                values[i] = sin(i*i)
                i >= 7+3np.n_proj && mode in (:cmp, :fsz) && (values[i+1] = cos(3i))
            end
            ini = joinpath(dir, "initial.def")
            write(ini,join(values," ")*"\n")
            M.read_opt_para_file!(d,ini)
            P.init_qp_weight!(d)
            complex_mode = M.get_all_complex_flag(d)
            @test complex_mode == (mode in (:cmp, :fsz))
            state = M.VMCOptimizationState(6, 2, np.n_proj, np.n_para, 1, 1, complex_mode, fsz)
            fsz ? M.update_slater_elm_fsz!(d,state) : M.update_slater_elm_fcmp!(d,state)
            cache = M.GrandCanonicalCache(UInt64,d,state)
            rng = MersenneTwister(702)
            mask, chain = M.canonical_chain(cache, rng)
            u = M.sector_updates(cache, state, chain)
            @test u !== nothing
            logold = M.sector_rebuild!(u, cache, mask)
            @test u.regular
            @test logold ≈ M.canonical_log_amplitude(cache,mask) atol=1e-10
            p.nvmc_sample = 40
            p.nvmc_warmup = 5
            samples = Pair{UInt64,Float64}[]
            _, burn = M.canonical_sample!(cache,state,rng,0,nothing,samples)
            @test length(samples) == p.nvmc_sample
            @test all(weight -> isapprox(weight, 1; atol=1e-8), last.(samples))
            @test all(count_ones(k & (k>>6)) == (path==6 ? 2 : 0) for (k,w) in samples)
            @test burn[1] == first(last(samples))
            @test sum(cache.counter[2:2:6]) > 0
            p.reweight = 0
            @test M.sector_updates(cache,state,chain) === nothing
        end
    end
end

@testset "Stored projected SR keeps particle labels and projects complete operators" begin
    M = MVMCOptimizers
    P = MVMCExpertModeParsers
    for mode in (:real, :cmp, :fsz), path in (4, 5, 6)
        fsz = mode == :fsz
        fsz && path == 6 && continue
        input = joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs")
        d = P.parse_expert_mode_files(joinpath(input, "namelist.def"))
        M.read_opt_para_file!(d, joinpath(input, "initial.def"))
        p = d.modpara
        p.nex_update_path, p.nelec, p.ncond = path, 2, 4
        p.nmp_trans, p.nsp_gauss_leg, p.nstore_o, p.reweight = 2, 1, 1, 1
        P.init_qp_weight!(d)
        counts = M._parameter_count_breakdown(d)
        complex_mode = M.get_all_complex_flag(d)
        state = M.VMCOptimizationState(6, 2, counts.n_proj, counts.n_para, 2, 1, complex_mode, fsz)
        fsz ? M.update_slater_elm_fsz!(d, state) : M.update_slater_elm_fcmp!(d, state)
        # A pair hop or exchange can be legal even when the first hop
        # alone would leave the selected sector.
        push!(d.pair_hop_terms, P.PairHopTerm(4, 0, 0.31))
        push!(d.exchange_terms, P.ExchangeTerm(0, 2, -0.27))
        push!(d.inter_all_terms, P.InterAllTerm(4,0,0,0, 1,1,2,1, 0.42, false))
        if complex_mode
            push!(d.nbody_inter_all, P.NBodyTerm([(4,0,0,0), (1,1,2,1), (1,0,1,0)], 0.3))
        end
        if fsz
            push!(d.transfer_terms, P.TransferTerm(0,1,0,0, 0.31+0.12im))
            push!(d.transfer_terms, P.TransferTerm(1,1,0,0, 0.28+0.07im))
        end
        cache = M.GrandCanonicalCache(UInt64, d, state)
        idx, spins = [1,0,3,2], [0,0,1,1]
        if path == 6
            idx[3:4] .= (0,1)
        elseif fsz
            idx, spins = [3,0,2,1], [1,0,1,0]
        end
        mask = sum(UInt64(1) << (i + 6s) for (i,s) in zip(idx, spins))
        logold = M.canonical_log_amplitude(cache, mask)
        @test isfinite(logold)
        visit = M.sector_visit(mask, idx, spins, 6, logold)
        other = M.sector_visit(mask, idx[[2,1,3,4]], spins[[2,1,3,4]], 6, logold - log(2))
        @test visit.orbitals != other.orbitals
        sr = state.sr_opt
        stored = complex_mode ? sr.sr_opt_o_store : sr.sr_opt_o_store_real
        M.sampled_sr_moments!(cache, state, [mask=>1.0, mask=>4.0, mask=>1.0], zeros(2))
        expected = (copy(stored), state.energy.etot)
        M.sampled_sr_moments!(cache, state, [visit, other, visit], zeros(2))
        @test state.energy.wc ≈ 6
        @test stored ≈ expected[1] rtol=1e-10
        @test state.energy.etot ≈ expected[2] atol=1e-10
        @test visit.orbitals == idx .+ 6 .* spins

        # A zero projection does not invalidate the whole state.
        p.reweight = 0
        state.slater_matrix.slater_elm[145:288] .= 0
        empty!(cache.amplitudes)
        work = M.sector_scratch(d, state, complex_mode)
        @test M.sector_measure!(cache, state, visit, work, complex_mode) === nothing
        M.sampled_sr_moments!(cache, state, [mask=>1.0, mask=>1.0], zeros(2))
        expected = (copy(stored), state.energy.etot)
        M.sampled_sr_moments!(cache, state, [visit, visit], zeros(2))
        @test stored ≈ expected[1]
        @test state.energy.etot ≈ expected[2]
        M.sampled_sr_moments!(cache, state, M.SectorVisit{UInt64}[], zeros(2))
        @test isempty(stored) && iszero(state.energy.wc)
    end
end

@testset "First-step Lanczos with per-visit weights" begin
    M = MVMCOptimizers
    P = MVMCExpertModeParsers
    for mode in (:real, :cmp)
        input = joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs")
        d = P.parse_expert_mode_files(joinpath(input, "namelist.def"))
        M.read_opt_para_file!(d, joinpath(input, "initial.def"))
        p = d.modpara
        p.nex_update_path, p.ncond, p.nelec = 4, 4, 2
        p.nmp_trans, p.lanczos_mode, p.reweight = 1, 2, 1
        push!(d.green_two_ex_terms, P.GreenTwoExTerm(0,0,0,0, 0,0,0,0))
        P.init_qp_weight!(d)
        nq = length(d.qp_weights.qp_full_weight)
        np = M._parameter_count_breakdown(d)
        state = M.VMCOptimizationState(6, 2, np.n_proj, 0, nq, 1, M.get_all_complex_flag(d), false)
        M.update_slater_elm_fcmp!(d, state)
        M.initialize_phys_quantities!(state, d)
        cache = M.GrandCanonicalCache(UInt64, d, state)
        phys = state.phys_quantities
        function moments(samples, owned = eachindex(samples))
            M.reset_phys_quantities!(state)
            visits = Dict{UInt64,Float64}()
            M.canonical_lanczos!(cache, phys, samples, owned, visits, nothing, nothing)
            arrays = (copy(phys.phys_lanczos_qqqq), copy(phys.phys_lanczos_qcisajsq),
                copy(phys.phys_lanczos_qcisajscktaltq), copy(phys.phys_lanczos_qcisajscktaltq_dc))
            return arrays, visits
        end
        a, b = UInt64(3 + 64*12), UInt64(5 + 64*10)
        ma, _ = moments([a=>1.0])
        mb, _ = moments([b=>1.0])
        samples = [b=>4.0, a=>0.25, b=>1.5, a=>2.0, zero(a)=>0.0]
        actual, visits = moments(samples, 2:5)
        @test visits == Dict(a=>2.25, b=>1.5)
        @test phys.lanczos_samples[1:4:end] == [0, 0.25, 1.5, 2, 0]
        for i in eachindex(actual)
            @test !iszero(ma[i])
            @test actual[i] ≈ 2.25ma[i] + 1.5mb[i] rtol=1e-13
        end
        mktempdir() do dir
            path = joinpath(dir, "oracle.dat")
            M.write_lanczos_oracle(path, d, state, nothing, samples)
            lines = readlines(path)
            @test length(lines) == 3
            @test startswith(lines[1], "sample 1 occ 1 1 0 0 0 0 0 0 1 1 0 0 lslq ")
        end
    end
end

@testset "t-J and doublon-only sectors" begin
    root=joinpath(@__DIR__, "reference")
    for path = 4:6, mode in (:real, :cmp), cal = 0:1
        mktempdir() do dir
            input=joinpath(dir, "input")
            cp(joinpath(root, "hubbard_chain_$mode", "inputs"), input)
            list=joinpath(input, "namelist.def")
            params=joinpath(input, "modpara.def")
            initial=joinpath(input, "initial.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"Ncond +\d+"=>"Ncond 4",
                    r"NExUpdatePath +\d+"=>"NExUpdatePath $path",
                    r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
                    r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
                    r"NVMCCalMode +\d+"=>"NVMCCalMode $cal",
                ),
            )
            output_dir=joinpath(dir, "native")
            if cal==0
                run_para_opt_from_namelist(
                    list;
                    mode,
                    nsteps = 3,
                    initial_def = initial,
                    output_dir,
                )
            else
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
            end
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            numbers(file) = parse.(Float64, split(read(file, String)))
            for table in (cal==0 ? ("out", "opt") : ("out", "cisajs", "cisajscktalt"))
                expected=numbers(
                    joinpath(root, "mvmc150", "sector", "$path$mode$(cal)_$table.dat"),
                )
                c=table=="opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native=cal==0 ? replace(c, "_001"=>"") : c
                @test numbers(joinpath(output_dir, native)) ≈ expected atol=1e-9 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ expected atol=1e-9 rtol=0
                end
            end
            if cal==1
                write(
                    params,
                    replace(
                        read(params, String),
                        r"NLanczosMode +0"=>"NLanczosMode 1",
                        r"NVMCSample +100"=>"NVMCSample 256",
                    ),
                    "\nNLanczosSupportMode 1\n",
                )
                if path==6
                    # Avoid the constant-energy state of uniform on-site U.
                    onsite=joinpath(input, "coulombintra.def")
                    write(
                        onsite,
                        replace(read(onsite, String), "4.000"=>"6.000"; count = 1),
                    )
                end
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
                external && run_mvmc_150(list; opt_para = initial)
                for table in ("ls_qqqq", "ls_out")
                    expected=numbers(
                        joinpath(root, "mvmc150", "sector", "$path$mode$(cal)_$table.dat"),
                    )
                    file="zvo_$(table)_001.dat"
                    @test numbers(joinpath(output_dir, file)) ≈ expected atol=1e-8 rtol=0
                    if external
                        @test numbers(joinpath(input, "output", file)) ≈ expected atol=1e-8 rtol=0
                    end
                end
            end
        end
    end
end

# C v1.5.0 fbe4d1da, fixed initial parameters and RndSeed=1.
@testset "Projected Lanczos guide and Green functions" begin
    mktempdir() do dir
        ref = joinpath(@__DIR__, "reference", "hubbard_chain_real")
        input = joinpath(dir, "input")
        cp(joinpath(ref, "inputs"), input)
        list = joinpath(input, "namelist.def")
        params = joinpath(input, "modpara.def")
        opt_para = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        text = replace(read(params, String), r"Ncond +\d+" => "Ncond 4",
            r"NExUpdatePath +\d+" => "NExUpdatePath 4",
            r"NVMCCalMode +\d+" => "NVMCCalMode 1",
            r"NVMCSample +\d+" => "NVMCSample 256")
        numbers(file) = parse.(Float64, split(read(file, String)))
        for mode in (1, 2)
            write(params, replace(text, r"NLanczosMode +0" => "NLanczosMode $mode"),
                "\nNLanczosSupportMode 1\n")
            if mode == 1
                open(io -> println(io, "DLanczosGuideEps 0.001"), params, "a")
            else
                cp(joinpath(ref, "physcal_ref", "inputs", "greentwoex.def"),
                   joinpath(input, "greentwoex.def"))
                open(io -> println(io, "\nTwoBodyGEx greentwoex.def"), list, "a")
            end
            run_phys_cal_from_namelist(list; mode=:real, opt_para, output_dir)
            if mode == 1
                @test numbers(joinpath(output_dir, "zvo_nzguide_001.dat")) ≈
                    [0.001, 256, 0, 0, 0, 256, 256, 1, 1.6799757810975284]
            else
                @test numbers(joinpath(output_dir, "zvo_ls_cisajscktaltex_001.dat")) ≈
                    [0, 0, 0.007970382780224678, 0, 0.18162097396172253, 0]
            end
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                for name in (mode == 1 ? ("nzguide",) :
                              ("ls_cisajs", "ls_cisajscktalt", "ls_cisajscktaltex"))
                    file = "zvo_$(name)_001.dat"
                    @test numbers(joinpath(output_dir, file)) ≈
                        numbers(joinpath(input, "output", file)) atol=1e-9 rtol=0
                end
            end
        end
    end
end

@testset "Projected t-J optimization with FSZ or OptTrans" begin
    for mode in (:fsz, :real)
        mktempdir() do dir
            input = joinpath(dir, "input")
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            initial_def = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "native")
            opt_trans = mode == :real
            path = opt_trans ? 4 : 5
            write(params, replace(read(params, String), r"Ncond +\d+" => "Ncond 4",
                r"NExUpdatePath +\d+" => "NExUpdatePath $path",
                r"NSROptItrStep +\d+" => "NSROptItrStep 3",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1"))
            if opt_trans
                open(io -> println(io, "\nOptTrans qpopttrans.def"), list, "a")
                open(joinpath(input, "qpopttrans.def"), "w") do io
                    println(io, "=====\nNQPOptTrans 2\n=====\n=====\n=====\n0 1.0\n1 0.35")
                    for t in 0:1, i in 0:5
                        println(io, "$t $i $(mod(i+t,6)) 1")
                    end
                end
                write(initial_def, strip(read(initial_def, String)), " 1 0 0 0.35 0 0\n")
            end
            result = run_para_opt_from_namelist(list; nsteps=3, mode, initial_def, output_dir, opt_trans)
            @test result.status == 0
            energies = [parse(Float64, first(split(row))) for row in readlines(joinpath(output_dir, "zvo_out.dat"))]
            expected = opt_trans ? [-0.009269362534933918, 0.01648103546832779, 0.02980009650400777] :
                                   [-4.335553644765468, -4.416142057027993, -4.396915199347629]
            @test energies ≈ expected atol=1e-9 rtol=0
        end
    end
end
