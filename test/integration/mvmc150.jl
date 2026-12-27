using Test
using Random: MersenneTwister
using MVMCExpertModeParsers
using MVMCOptimizers

@testset "mVMC 1.5.0 Expert operators" begin
    reference = joinpath(@__DIR__, "reference")
    root = joinpath(reference, "hubbard_chain_real", "physcal_ref")
    oracle = joinpath(reference, "mvmc150")
    for mode in (:real, :cmp)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(root, "inputs"), input)
            namelist = joinpath(input, "namelist.def")
            modpara = joinpath(input, "modpara.def")
            output = joinpath(dir, "results")
            write(
                modpara,
                replace(read(modpara, String), r"NLanczosMode +2" => "NLanczosMode 0"),
                "OutputDir $output\n",
            )
            cp(joinpath(oracle, "nbody.def"), joinpath(input, "nbody.def"))
            open(namelist, "a") do io
                println(io, "NBodyG nbody.def")
                if mode == :cmp
                    orbital = joinpath(input, "orbitalidx.def")
                    write(
                        orbital,
                        replace(
                            read(orbital, String),
                            r"ComplexType +0" => "ComplexType 1",
                        ),
                    )
                    cp(joinpath(oracle, "nbodyint.def"), joinpath(input, "nbodyint.def"))
                    println(io, "NBodyInterAll nbodyint.def")
                end
            end
            opt_para = joinpath(root, "zqp_opt.dat")
            result = run_phys_cal_from_namelist(namelist; mode, opt_para)
            @test result.output_dir == output
            for kind in ("NBodyG", "out")
                expected = readlines(joinpath(oracle, "$(mode)_$kind.dat"))
                actual = readlines(joinpath(output, "zvo_$(kind)_001.dat"))
                @test length(actual) == length(expected)
                for (got, ref) in zip(actual, expected)
                    nums = parse.(Float64, split(got))
                    vals = parse.(Float64, split(ref))
                    @test nums ≈ vals atol = 1e-10 rtol = 0
                end
            end
            if haskey(ENV, "MVMC_150_BIN")
                rm(output; recursive = true)
                @test run_mvmc_150(namelist; opt_para) == input
                for kind in ("NBodyG", "out")
                    actual = read(joinpath(output, "zvo_$(kind)_001.dat"), String)
                    ref = read(joinpath(oracle, "$(mode)_$kind.dat"), String)
                    @test parse.(Float64, split(actual)) ≈ parse.(Float64, split(ref)) atol =
                        1e-10
                end
            end
        end
    end
end

@testset "mVMC 1.5.0 N-body and anomalous records" begin
    mktempdir() do dir
        root = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "S1", "inputs"), root)
        list = joinpath(root, "namelist.def")
        open(list, "a") do io
            println(io, "NBodyInterAll interaction.def")
        end
        write(joinpath(root, "interaction.def"),
              "===\nNNBodyInterAll 1\n===\n===\n===\n1 0 0 0 0 0.2 0\n")
        parse_data() = parse_expert_mode_files(list)
        expected = parse_data()
        for file in ("pair.def", "anomalousg.def", "nbodyg.def", "interaction.def")
            path = joinpath(root, file)
            lines = readlines(path)
            body = join(lines[6:end], "\n  # next record\n\n")
            write(path, join(lines[1:5], "\n"), "\n# comment\n\n", body, "\n   \n")
            clean = read(path, String)
            for extra in ("\n" * lines[6], " # trailing comment", " extra")
                write(path, rstrip(clean), extra, "\n")
                @test_throws ErrorException parse_data()
            end
            write(path, clean)
        end
        data = parse_data()
        @test data.anomalous_terms == expected.anomalous_terms
        @test data.anomalous_g == expected.anomalous_g
        for key in (:nbody_g, :nbody_inter_all)
            a, b = only(getproperty(data, key)), only(getproperty(expected, key))
            @test a.factors == b.factors
            @test a.value == b.value
        end

        # Fixed-width Trans records still count every physical line.
        trans = joinpath(root, "trans.def")
        original = read(trans, String)
        write(trans, original, "\n# extra line\n")
        @test_throws ErrorException parse_data()
        write(trans, original)

        for (file, kind) in (("pair.def", "AnomalousTerm"), ("anomalousg.def", "AnomalousG"))
            path = joinpath(root, file)
            header = "===\nN$kind 0\n===\n===\n===\n"
            for invalid in ("Count 0", "N$kind 0x0", "N$kind -1", "N$kind 1", "N$kind 0 extra")
                write(path, replace(header, "N$kind 0" => invalid))
                @test_throws ErrorException parse_data()
            end
            write(path, header)
        end
        @test isempty(parse_data().anomalous_terms)
        @test isempty(parse_data().anomalous_g)
        modpara = joinpath(root, "modpara.def")
        original = read(modpara, String)
        write(modpara, replace(original, "NVMCCalMode 1" => "NVMCCalMode 0"))
        @test_throws "AnomalousG requires NVMCCalMode=1" parse_data()
        write(modpara, replace(original, "NGrandCanonical 1" => "NGrandCanonical 0"))
        @test_throws "requires NGrandCanonical=1" parse_data()
    end
end

@testset "mVMC 1.5.0 malformed or unsupported inputs are fatal" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        modpara = joinpath(dir, "modpara.def")
        write(modpara, "Nsite 6\n")
        for (key, row) in [
            ("Trans", "0 0 1 0 1.0"),
            ("InterAll", "0 0 1 0 2 1 3 1 1.0"),
            ("OneBodyG", "0 0 1 0\n"),
            ("TwoBodyG", "0 0 1 0 2 1 3 2"),
            ("NBodyG", "1 0 0 6 0"),
            ("NBodyG", "2 0 0 1 0"),
            ("NBodyInterAll", "0 1 0"),
            ("NBodyInterAll", "1 0 0 1 0 0.1 NaN"),
            ("BF", ""),
            ("AnomalousTerm", ""),
            ("InUpdateWeight", ""),
        ]
            write(list, "$key rows.def\nModPara modpara.def\n")
            write(joinpath(dir, "rows.def"), "===\nCount 1\n===\n===\n===\n$row\n")
            @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(list)
        end
        write(list, "ModPara modpara.def\n")
        for option in (
            "NVMCInterval 0",
            "NVMCSample 1.5",
            "NGrandCanonical 1",
            "NLanczosStep 3",
            "NLanczosEstimatorMode 1",
            "DLanczosGuideEps 0.1",
            "OutputDir two paths",
        )
            write(modpara, "Nsite 6\n$option\n")
            @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(list)
        end
    end
end

@testset "mVMC 1.5.0 weighted spin updates" begin
    root = joinpath(@__DIR__, "reference", "heisenberg_chain_fsz", "physcal_ref")
    oracle = joinpath(@__DIR__, "reference", "mvmc150")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "inputs"), input)
        namelist = joinpath(input, "namelist.def")
        open(namelist, "a") do io
            println(io, "InUpdateWeight weights.def")
        end
        weights = joinpath(input, "weights.def")
        cp(joinpath(oracle, "weights.def"), weights)
        output_dir = joinpath(dir, "julia")
        opt_para = joinpath(root, "zqp_opt.dat")
        run_phys_cal_from_namelist(namelist; opt_para, mode = :fsz, output_dir)
        ref = parse.(Float64, split(read(joinpath(oracle, "weighted_out.dat"), String)))
        got = parse.(Float64, split(read(joinpath(output_dir, "zvo_out_001.dat"), String)))
        @test got ≈ ref atol = 1e-9 rtol = 0
        # Compare C 1.5.0 OutputTime fields up to the wall-clock timestamp.
        timing = readlines(joinpath(output_dir, "zvo_time_001.dat"))
        @test length(timing) == 2
        @test split(first(split(timing[1], ':'))) ==
              split("00000 acc_hop acc_ex acc_lsf n_hop n_ex n_lsf acc_psf n_psf")
        @test split(first(split(timing[2], ':'))) ==
              split("00001 0.00000 0.40169 0.18717 0 356 187 0.01674 717")
        for rows in (
            "Exchange 1\nExchange 1",
            "Exchange 0\nPairSpinFlip 0",
            "LocalSpinFlip -1\nExchange 2",
            "Other 1\nExchange 2",
        )
            write(weights, "===\nNUpdateWeight 2\n===\n===\n===\n$rows\n")
            @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(
                namelist,
            )
        end
    end
end

@testset "mVMC 1.5.0 Kondo pair count" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        modpara = joinpath(dir, "modpara.def")
        write(list, "ModPara modpara.def\n")
        write(modpara, "Nsite 6\nNLocSpin 3\nNcond 3\n")
        @test MVMCExpertModeParsers.parse_expert_mode_files(list).modpara.nelec == 3
        write(modpara, "Nsite 6\nNLocSpin 3\nNcond 2\n")
        @test_throws ErrorException MVMCExpertModeParsers.parse_expert_mode_files(list)
    end
end

@testset "mVMC 1.5.0 SR-CG with no active parameter" begin
    mktempdir() do dir
        data = MVMCExpertModeParsers.ExpertModeData()
        MVMCOptimizers._write_srinfo!(
            data,
            2,
            0,
            2,
            0,
            1.0,
            0.0,
            Int[],
            Float64[],
            0,
            dir,
            true,
        )
        row = split(last(readlines(joinpath(dir, "zvo_SRinfo.dat"))))
        @test parse.(Float64, row[(end-2):end]) == [0, -1, 0]
    end
end

include("lanczos2.jl")
include("lanczos2_audit.jl")
include("lanczos_sampling.jl")
include("grand_canonical.jl")
include("gc_input_dump.jl")
include("gc_state_dump.jl")
include("gc_move_stats.jl")
include("gc_threading.jl")
include("gc_lanczos_audit.jl")
include("gc_sr_dump.jl")
include("backflow.jl")
include("lanczos_oracle.jl")
include("sector.jl")
include("stabilized_lanczos.jl")
include("real_rbm.jl")
include("optimization_lanczos_flags.jl")

@testset "mVMC 1.5.0 scalar interaction definitions" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_real", "inputs"), input)
        list = joinpath(input, "namelist.def")
        base = replace(read(list, String), r"(?m)^ *CoulombIntra.*\n" => "")
        parse_list() = MVMCExpertModeParsers.parse_expert_mode_files(list)
        for (kind, field) in (
            ("CoulombIntra", :coulomb_intra_terms),
            ("CoulombInter", :coulomb_inter_terms),
            ("Hund", :hund_terms),
            ("Exchange", :exchange_terms),
            ("PairHop", :pair_hop_terms),
        )
            filename = "test_$kind.def"
            path = joinpath(input, filename)
            write(list, base, "\n$(lowercase(kind)) $filename\n")
            @test_throws filename parse_list()
            header = "=====\nN$kind 1\n=====\n=====\n=====\n"
            indices = kind == "CoulombIntra" ? "0" : "0 5"
            valid = "$indices -1.25\n"
            write(path, header, valid)
            terms = getproperty(parse_list(), field)
            @test length(terms) == (kind == "PairHop" ? 2 : 1)
            @test all(t -> t.value == -1.25, terms)
            if kind == "PairHop"
                @test [(t.site1, t.site2) for t in terms] == [(0, 5), (5, 0)]
            end
            for rows in (
                "", valid * valid, valid * "\n", "$indices\n", "$indices 1 2\n",
                "$indices NaN\n", "$indices Inf\n", "$indices bad\n",
                replace(valid, "0" => "-1"),
                kind == "CoulombIntra" ? "6 1\n" : "0 6 1\n",
            )
                write(path, header, rows)
                @test_throws filename parse_list()
            end
        end
    end
end

@testset "mVMC 1.5.0 complex RBM with real orbitals" begin
    ref = joinpath(@__DIR__, "reference")
    for cal in 0:1
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(ref, "general_rbm_cmp", "inputs"), input)
            orbital = joinpath(input, "orbitalidx.def")
            write(orbital, replace(read(orbital, String), r"ComplexType\s+1" => "ComplexType 0"))
            params = joinpath(input, "modpara.def")
            write(params, replace(
                read(params, String),
                r"NSROptItrStep +\d+" => "NSROptItrStep 3",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                r"NVMCCalMode +\d+" => "NVMCCalMode $cal",
            ))
            list = joinpath(input, "namelist.def")
            data = MVMCExpertModeParsers.parse_expert_mode_files(list)
            @test !any(t -> t.is_complex, data.orbital_terms)
            @test MVMCOptimizers.get_all_complex_flag(data)
            MVMCExpertModeParsers.init_parameter!(data; rng=MersenneTwister(12395))
            @test any(t -> !isreal(t.value), data.general_rbm_phys_hidden_terms)
            # Preserve all RBM phases and zero only the trailing Slater imaginary parts.
            initial = joinpath(input, "initial.def")
            triplets = reshape(String.(split(read(initial, String))), 3, :)
            norb = MVMCExpertModeParsers.count_orbital_parameters(data)
            triplets[2, (end-norb+1):end] .= "0"
            write(initial, join(vec(triplets), " "), "\n")
            output_dir = joinpath(dir, "native")
            if cal == 0
                run_para_opt_from_namelist(list; mode=:cmp, initial_def=initial, nsteps=3, output_dir)
            else
                run_phys_cal_from_namelist(list; mode=:cmp, opt_para=initial, output_dir)
            end
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para=initial)
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in (cal == 0 ? ("out", "opt") : ("out", "cisajs", "cisajscktalt"))
                oracle = numbers(joinpath(ref, "mvmc150", "rbm", "mixed_$(cal)_$table.dat"))
                c = table == "opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native = cal == 1 ? c : replace(c, "_001" => "")
                @test numbers(joinpath(output_dir, native)) ≈ oracle atol=1e-8 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ oracle atol=1e-8 rtol=0
                end
            end
        end
    end
end

@testset "Custom mVMC data and parameter file heads" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_real", "inputs"), input)
        para = joinpath(input, "modpara.def")
        text = replace(read(para, String), "zvo" => "density", "zqp" => "restart")
        output = joinpath(dir, "nested", "results")
        write(para, text, "\nOutputDir $output\n")
        result = run_para_opt_from_namelist(joinpath(input, "namelist.def"); mode=:real, nsteps=1, nsmp=1)
        @test result.status == 0
        @test result.zvo_first_n == strip.(readlines(joinpath(output, "density_out.dat")))
        @test isfile(joinpath(output, "restart_opt.dat"))
        timing = readlines(joinpath(output, "density_time_001.dat"))
        @test length(timing) == 2
        @test split(first(split(timing[1], ':'))) ==
              split("00000 acc_hop acc_ex acc_lsf n_hop n_ex n_lsf")
        @test !isfile(joinpath(output, "zvo_out.dat"))
    end
end

@testset "General orbital spin projection input in mVMC 1.5.0" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_fsz", "inputs"), input)
        list = joinpath(input, "namelist.def")
        para = joinpath(input, "modpara.def")
        text = read(para, String) * "\nNSPGaussLeg 3\n"
        write(para, text)
        data = @test_logs (:warn, r"Setting NSPGaussLeg to 1") match_mode=:any MVMCExpertModeParsers.parse_expert_mode_files(list)
        @test data.modpara.nsp_gauss_leg == 1
        @test MVMCOptimizers.get_n_qp_full(data) == 1
        write(para, replace(text, r"NLanczosMode +0" => "NLanczosMode 1",
                            r"NVMCCalMode +0" => "NVMCCalMode 1"))
        @test_throws "FSZ Lanczos requires input NSPGaussLeg" MVMCExpertModeParsers.parse_expert_mode_files(list)
        write(para, text * "NGrandCanonical 1\n")
        @test_throws "GC spin projection requires anti-parallel pairing" MVMCExpertModeParsers.parse_expert_mode_files(list)
    end
end

@testset "LocSpin errors stop the calculation" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "kondo_chain_real", "physcal_ref", "inputs"), input)
        list = joinpath(input, "namelist.def")
        path = joinpath(input, "locspn.def")
        header = "===\nLocalized 4\n===\n===\n===\n"
        rows = ["$i $(Int(i < 4))" for i in 0:7]
        measure() = run_phys_cal_from_namelist(list; mode=:real, opt_para=nothing, output_dir=joinpath(dir, "julia"))
        check_c = haskey(ENV, "MVMC_150_BIN")
        write(path, header, join(reverse(rows), "\n"))
        @test parse_expert_mode_files(list).modpara.nlocspin == 4
        check_c && run_mvmc_150(list)
        for (last_row, message) in (("7 1", "flag count"), ("8 0", "Site index"),
                                    ("7 2", "flag must be 0 or 1"), ("6 0", "Duplicate"),
                                    ("", "Missing"), ("not-an-index", "Malformed"))
            write(path, header, join(rows[1:end-1], "\n"), "\n", last_row)
            @test_throws message measure()
            check_c && @test_throws ProcessFailedException run_mvmc_150(list)
        end
        write(list, replace(read(list, String), r"(?m)^\s*LocSpin\s+\S+\s*$" => ""))
        @test_throws "Missing required LocSpin" measure()
        check_c && @test_throws ProcessFailedException run_mvmc_150(list)
    end
end

@testset "mVMC 1.5 FSZ positional orbital masks" begin
    mktempdir() do dir
        input = joinpath(dir, "input")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_fsz", "inputs"), input)
        list = joinpath(input, "namelist.def")
        rows = readlines(list)
        i = findfirst(line -> startswith(strip(line), "Orbital "), rows)
        j = findfirst(line -> startswith(strip(line), "OrbitalParallel "), rows)
        rows[i], rows[j] = rows[j], rows[i]
        g = findfirst(line -> startswith(strip(line), "Gutzwiller "), rows)
        jastrow = findfirst(line -> startswith(strip(line), "Jastrow "), rows)
        rows[g], rows[jastrow] = rows[jastrow], rows[g]
        write(list, join(rows, "\n"), "\n")
        for name in ("orbitalidx.def", "orbitalidxpara.def")
            path = joinpath(input, name)
            lines = readlines(path)
            count = parse(Int, split(lines[2])[2])
            lines[2] = "Sites $count"
            # C reads both masks by position. Rotate the labels and pack
            # all flags onto one line to distinguish this from keyed input.
            flags = ["$k $(Int((k+2)%3 != 0))" for k in 0:count-1]
            write(path, join(lines[1:end-count], "\n"), "\n", join(circshift(flags,-2), " "), "\n")
        end
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NSROptItrStep +\d+" => "NSROptItrStep 3",
            r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
            r"NVMCSample +\d+" => "NVMCSample 128",
            r"NMPTrans +-?\d+" => "NMPTrans 1",
            r"RndSeed +\d+" => "RndSeed 123",
            r"DSROptRedCut +[.\d]+" => "DSROptRedCut 0.00001",
        ))
        initial = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        run_para_opt_from_namelist(list; mode=:fsz, initial_def=initial, nsteps=3, output_dir)
        numbers(path) = parse.(Float64, split(read(path, String)))
        energies = numbers(joinpath(output_dir, "zvo_out.dat"))[1:6:end]
        # C v1.5.0, single rank
        @test energies ≈ [-3.858458039589603, -4.017859357773239, -3.898493428828388] atol=1e-8 rtol=0
        info = readlines(joinpath(output_dir, "zvo_SRinfo.dat"))[2:end]
        @test [parse(Int, split(line)[3]) for line in info] == [55,55,55]
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list; opt_para=initial)
            for file in ("zvo_out_001.dat", "zvo_var_001.dat", "zqp_opt.dat")
                reference = numbers(joinpath(input, "output", file))
                values = numbers(joinpath(output_dir, replace(file, "_001"=>"")))
                @test values ≈ reference atol=1e-8 rtol=1e-8
            end
        end

        # The full Slater overlay wins even when the namelist lists an
        # antiparallel override after it. Pack triples across line breaks.
        data = parse_expert_mode_files(list)
        n = data.modpara.n_orbital_idx
        a = data.n_orbital_anti_parallel
        header(k) = "=====\nN $k\n=====\n=====\n=====\n"
        fields = reshape(split(read(initial, String)), 3, :)[:,end-n+1:end]
        tokens = split(join(("$i $(fields[1,i+1]) $(fields[2,i+1])" for i in n-1:-1:0), " "))
        write(joinpath(input, "all.def"), header(n),
              join((join(row," ") for row in Iterators.partition(tokens,5)), "\n"), "\n")
        write(joinpath(input, "anti.def"), header(a), join(("$i 0 0" for i in 0:a-1), " "), "\n")
        open(list, "a") do io
            println(io, "InOrbitalGeneral all.def")
            println(io, "InOrbitalAntiParallel anti.def")
        end
        other = joinpath(dir, "overlaid")
        run_para_opt_from_namelist(list; mode=:fsz, initial_def=initial, nsteps=3, output_dir=other)
        opt = numbers(joinpath(output_dir, "zqp_opt.dat"))
        @test numbers(joinpath(other, "zqp_opt.dat")) ≈ opt atol=1e-8 rtol=1e-8
        if haskey(ENV, "MVMC_150_BIN")
            rm(joinpath(input, "output", "zqp_opt.dat"))
            run_mvmc_150(list; opt_para=initial)
            @test numbers(joinpath(input, "output", "zqp_opt.dat")) ≈ opt atol=1e-8 rtol=1e-8
        end
    end
end

@testset "mVMC 1.5 numeric ModPara inputs" begin
    mktempdir() do dir
        input = joinpath(dir, "input")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_fsz", "inputs"), input)
        list = joinpath(input, "namelist.def")
        path = joinpath(input, "modpara.def")
        contents = read(path, String)
        for (key, value) in (("NVMCCalMode", ".9"), ("NSROptItrStep", "2.9"),
                             ("NSROptItrSmp", "1.25"), ("Nsite", "6.8"), ("Ncond", "6e0"),
                             ("NStore", "1.5"), ("NDataIdxStart", "3.9"), ("RndSeed", "231.5"),
                             ("NSplitSize", "1e0"), ("NVMCWarmUp", "2.75"),
                             ("NExUpdatePath", "0.1"), ("NVMCSample", "2.5e1"))
            contents = replace(contents, Regex("(?m)^$key[ \\t]+.*\$") => "$key $value")
        end
        write(path, contents)
        @test parse_expert_mode_files(list).modpara.nsr_opt_itr_step == 2
        initial = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        run_para_opt_from_namelist(list; mode=:fsz, initial_def=initial, nsteps=2, output_dir)
        numbers(file) = parse.(Float64, split(read(file, String)))
        # Two SR steps from the C v1.5.0 run, including the truncated RNG seed.
        energies = numbers(joinpath(output_dir, "zvo_out.dat"))[1:6:end]
        @test energies ≈ [-3.855987427159456, -4.110775381804311] atol=1e-8 rtol=0
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list; opt_para=initial)
            for file in ("zvo_out_003.dat", "zvo_var_003.dat", "zqp_opt.dat")
                reference = numbers(joinpath(input, "output", file))
                actual = numbers(joinpath(output_dir, replace(file, "_003"=>"")))
                @test actual ≈ reference atol=1e-8 rtol=1e-8
            end
        end
    end
end
