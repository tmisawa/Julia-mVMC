using Test
using MVMCExpertModeParsers

@testset "C CheckWords ignores ModPara keyword case, preserving values" begin
    parse_options = MVMCExpertModeParsers.parse_modpara_content
    result = parse_options("""
        nVmCcaLmOdE 1
        nlanczosmode 1
        NLANCZOSESTIMATORMODE 1
        ndataqtysmp 2
        RNDSEED 173
        nexupdatepath 4
        nsroptitrstep 17
        dsroptstepdt 0.007
        NSTORE 0
        OutputDir MyRun
        CDATAFILEHEAD MyData
        """)
    @test result.success
    p = result.data
    @test (p.vmc_calc_mode, p.lanczos_mode, p.stabilized_lanczos) == (1, 1, true)
    @test (p.n_data_qty_smp, p.rnd_seed, p.nex_update_path) == (2, 173, 4)
    @test (p.nsr_opt_itr_step, p.dsr_opt_step_dt, p.nstore_o) == (17, 0.007, 0)
    @test (p.output_dir, p.c_data_file_head) == ("MyRun", "MyData")
    @test !parse_options("nvmccalmode 1\nnlanczosmode 2\nDLanczosGuideEps 0.1").success
end

@testset "C 1.5 RBM ratio block size" begin
    parse_options = MVMCExpertModeParsers.parse_modpara_content
    @test parse_options("Nsite 4").data.nblock_size_rbm_ratio == 200
    for (input, expected) in ((1, 8), (7, 8), (8, 8), (15, 8), (16, 16), (17, 16), (200, 200))
        @test parse_options("NBlockSize_RBMRatio $input").data.nblock_size_rbm_ratio == expected
    end
end

@testset "C 1.5 grand canonical spin and workspace bounds" begin
    parse_options = MVMCExpertModeParsers.parse_modpara_content
    for key in ("Nsite", "Ne")
        @test parse_options("$key 1073741823").success
        @test !parse_options("$key 1073741824").success
    end
    for r in (1, -4, 2147483647)
        limit = typemax(Cint) ÷ (2Int64(abs(r)) + 5)
        options(g) = parse_options("NSPGaussLeg $g\nNMPTrans $r\nNGrandCanonical 1")
        @test !options(0).success
        @test !options(limit + 1).success
        limit > 0 && @test options(limit).success
    end
    for key in ("NSPGaussLeg", "NSPStot", "2Sz")
        for value in ("1.0", "1 extra", "1 # comment", "= 1", "2147483648")
            @test !parse_options("$key $value\nNGrandCanonical 1").success
        end
        @test parse_options("NGrandCanonical 1\n$key +1").success
    end
    canonical = parse_options("NSPGaussLeg 4.0\nNSPStot 1e0")
    @test canonical.success
    @test (canonical.data.nsp_gauss_leg, canonical.data.nsp_stot) == (4, 1)
    @test parse_options("2Sz 2.0").data.two_sz == 2
    @test parse_options("2Sz -1.0\nNGrandCanonical 1"; antiparallel=false).data.two_sz == -1
    for width in (255, 256)
        result = parse_options(rpad("2Sz -1", width) * "\nNGrandCanonical 1"; antiparallel=false)
        @test result.success == (width == 255)
    end
    for value in ("garbage", "2147483648", "0 extra", "0" * repeat(" ", 250))
        @test !parse_options("2Sz $value\nNGrandCanonical 1\n2Sz 0").success
        @test parse_options("2Sz $value\n2Sz 0\nNGrandCanonical 0").success
    end
    @test parse_options("2Sz 2\n2Sz 0\nNGrandCanonical 1").data.two_sz == 0
    for key in ("NSPGaussLeg", "NSPStot", "2Sz")
        @test parse_options(rpad("$key 1", 254) * "\nNGrandCanonical 1").success
        @test !parse_options(rpad("$key 1", 255) * "\nNGrandCanonical 1").success
    end
    # Unlike 2Sz, the other spin records use only the final occurrence.
    for key in ("NSPGaussLeg", "NSPStot")
        @test parse_options("$key bad\n$key 1\nNGrandCanonical 1").success
    end
end

@testset "C 1.5 optimization step contract" begin
    parse_options = MVMCExpertModeParsers.parse_modpara_content
    for (step, sample) in ((0, 1), (-1, 1), (10, 0), (10, -1), (10, 11))
        result = parse_options(
            "NVMCCalMode 0\nNSROptItrStep $step\nNSROptItrSmp $sample",
        )
        @test !result.success
    end
    @test parse_options(
        "NVMCCalMode 0\nNSROptItrStep 10\nNSROptItrSmp 10",
    ).success
    @test parse_options(
        "NVMCCalMode 0\nNSROptItrStep 10\nNSROptItrSmp 1",
    ).success
    # readdef.c applies these checks only when NVMCCalMode=0.
    @test parse_options(
        "NVMCCalMode 1\nNSROptItrStep 0\nNSROptItrSmp 0",
    ).success
end

@testset "C 1.5 ModPara and electron counts" begin
    parse_options = MVMCExpertModeParsers.parse_modpara_content
    for row in ("NMPTrans 0", "NMPTrans -2147483648", "NMPTrans 2147483648",
                "NMPTrans 1.0", "NMPTrans 1 # comment", "NMPTrans 1 extra",
                "NMPTrans 0x1", "NSRCG 3", "NSRCG -1", "NSRCG bad", "Nsite",
                "RndSeed =", "NSplitSize 0", "NSplitSize 2\nNSRCG 1")
        @test !parse_options(row).success
    end
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        para = joinpath(dir, "modpara.def")
        write(list, "ModPara modpara.def\n")
        for row in ("Ne 0", "Ne -1", "Ne 4", "Ncond 0", "Ncond 8",
                    "NLocalSpin 2\nNcond 4", "NLocalSpin 3\nNcond 1",
                    "NLocalSpin 2\nNe 3")
            write(para, "Nsite 3\n$row\n")
            @test_throws ErrorException parse_expert_mode_files(list)
        end
        for row in ("Ne 2", "Nelectron 2", "NLocalSpin 2\nNcond 2", "NlocalSpin 1\nNcond 3")
            write(para, "Nsite 3\n$row\n")
            @test parse_expert_mode_files(list).modpara.nelec == 2
        end
    end
end

@testset "C 1.5 projection coefficient and permutation validation" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        para = joinpath(dir, "modpara.def")
        qp = joinpath(dir, "qp.def")
        opt = joinpath(dir, "opt.def")
        set_mode(n) = write(para, "Nsite 2\nNe 1\nNMPTrans $n\n")
        set_mode(-1)
        write(list, "ModPara modpara.def\nOptTrans opt.def\nTransSym qp.def\n")
        normal = "===\nNQPTrans 2\n===\n===\n===\n1 0.75\n0 0.25\n" *
                 "1 0 0 1\n1 1 1 1\n0 1 0 -1\n0 0 1 1\n"
        write(qp, normal)
        write(opt, replace(normal, "NQPTrans" => "NQPOptTrans"))
        data = parse_expert_mode_files(list)
        @test data.qp_trans == data.qp_opt_trans == [[1, 0], [0, 1]]
        @test data.qp_trans_inv == [[1, 0], [0, 1]]
        @test data.qp_trans_sgn == data.qp_opt_trans_sgn == [[1, -1], [1, 1]]
        @test data.para_qp_trans == data.opt_trans == [0.25, 0.75]
        for n in (-3, 3)
            set_mode(n)
            @test_throws ErrorException parse_expert_mode_files(list)
        end
        set_mode(-1)
        for (path, header) in ((qp, "NQPTrans"), (opt, "NQPOptTrans"))
            valid = read(path, String)
            for (from, to) in (
                (header, lowercase(header)), ("$header 2", "$header 0"),
                ("$header 2", "$header 2 extra"), ("$header 2", "$header 2147483648"),
                ("1 0.75", "0 0.75"), ("1 0.75", "1 Inf"), ("1 0.75", "2 1"),
                ("1 0.75", "1 1 0 extra"), ("0 0 1 1", "0 0 1"),
                ("0 0 1 1", "0 0 1 0"), ("0 0 1 1", "0 0 1 1 1"),
                ("0 0 1 1", "0 0 0 1"), ("0 0 1 1", "0 1 1 1"),
                ("0 0 1 1", "0 0 2 1"), ("0 0 1 1", "0 -1 1 1"),
                ("0 0 1 1", "2 0 1 1"), ("0 0 1 1\n", ""),
                ("0 0 1 1", "0 0 1 1\n0 0 1 1"),
            )
                write(path, replace(valid, from => to))
                @test_throws ErrorException parse_expert_mode_files(list)
            end
            write(path, valid)
        end
        set_mode(1)
        for path in (qp, opt)
            write(path, replace(read(path, String), "0 1 0 -1" => "0 1 0"))
        end
        @test parse_expert_mode_files(list).qp_trans_sgn == [[1, 1], [1, 1]]
        write(opt, replace(read(opt, String), "1 0.75" => "1 0.75 0"))
        @test_throws ErrorException parse_expert_mode_files(list)
        rm(qp)
        write(list, "ModPara modpara.def\nTransSym qp.def\n")
        @test_throws ErrorException parse_expert_mode_files(list)
    end
end

@testset "C 1.5 antiperiodic OrbitalGeneral" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        file = joinpath(dir, "orbital.def")
        write(list, "ModPara modpara.def\nOrbitalGeneral orbital.def\nTransSym qp.def\n")
        write(joinpath(dir, "modpara.def"), "Nsite 2\nNe 1\nNMPTrans -1\n")
        write(joinpath(dir, "qp.def"), "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0 1\n0 1 1 1\n")
        header = "===\nNOrbitalIdx 2\nComplexType 1\n===\n===\n"
        rows = "0 0 1 0 0 -1\n0 0 0 1 1 1\n0 0 1 1 1 1\n1 0 0 1 0 1\n1 0 1 1 1 1\n0 1 1 1 0 1\n"
        flags = "1 0\n0 1\n"
        write(file, header, rows, flags, "  \n\n")
        general = parse_expert_mode_files(list)
        @test length(general.orbital_terms) == 6
        @test general.optimization_flags == Bool[1,1,0,0]
        for row in ("0 0 1 0 0", "0 0 1 0 0 -1 1", "0 0 1 0 0 0", "0 0 1 0 0 1.0",
                    "0 0 1 0 2 1", "1 0 0 0 0 1", "0 0 0 0 0 1", "0 0 0 1 0 1")
            write(file, header, replace(rows, "0 0 1 0 0 -1" => row), flags)
            @test_throws ErrorException parse_expert_mode_files(list)
        end
        for bad in ("1 0\n1 1", "0 0\n1 2", "0 0\n1 1 1", "0 0", "0 0\n1 1\n1 1")
            write(file, header, rows, bad)
            @test_throws ErrorException parse_expert_mode_files(list)
        end
        flattened = join(("$i $j 0 1\n" for i in 0:3 for j in (i+1):3))
        write(file, header, flattened, flags)
        @test_throws ErrorException parse_expert_mode_files(list)

        # With periodic boundaries the same labels are positional, and
        # GetInfoOpt permits multiple flag pairs on one line.
        write(joinpath(dir, "modpara.def"), "Nsite 2\nNe 1\nNMPTrans 1\n")
        write(joinpath(dir, "qp.def"), "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0\n0 1 1\n")
        write(file, header, rows, "1 0 0 1\n")
        @test parse_expert_mode_files(list).optimization_flags == Bool[0,0,1,1]
    end
end

@testset "C 1.5 InterAll spin conservation at fixed magnetization" begin
    mktempdir() do dir
        # Each bilinear changes spin. The product conserves total Sz.
        input = joinpath(dir, "stan.in")
        write(joinpath(dir, "interall.def"), """
            =====
            NInterAll 2
            =====
            =====
            =====
            0 0 0 1 1 1 1 0 1.0 0.0
            1 0 1 1 0 1 0 0 1.0 0.0
            """)
        base = "model=Hubbard\nlattice=chain\nL=4\nnelec=4\nt=1\nNVMCCalMode=1\n"
        for sz in (-2, 0, 2, -1)
            write(input, base, "2Sz=$sz\n")
            list = generate_standard_inputs(input; output_dir=dir)
            open(io -> println(io, "InterAll interall.def"), list, "a")
            if sz == -1
                @test length(parse_expert_mode_files(list).inter_all_terms) == 2
            else
                @test_throws ArgumentError parse_expert_mode_files(list)
            end
        end
        write(input, base, "2Sz=0\nNLanczosMode=1\nOutputMode=none\n")
        list = generate_standard_inputs(input; output_dir=dir)
        open(io -> println(io, "NLanczosEstimatorMode 1"), joinpath(dir, "modpara.def"), "a")
        open(io -> println(io, "LsInterAll interall.def"), list, "a")
        @test_throws ArgumentError parse_expert_mode_files(list)
    end
end

@testset "Listed spin, orbital and RBM definitions must exist" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        for name in ("LocSpin", "Orbital", "OrbitalParallel", "OrbitalAntiParallel", "QPTrans")
            write(list, "$name missing.def\n")
            @test_throws "Required $name file not found" parse_expert_mode_files(list)
        end
        for family in ("Charge", "Spin", "General"), part in ("PhysLayer", "HiddenLayer", "PhysHidden")
            name = "$(family)RBM_$part"
            write(list, lowercase(name), " missing.def\n")
            @test_throws "Required $name file not found" parse_expert_mode_files(list)
        end
    end
end

@testset "LocSpin header and complete site table" begin
    M = MVMCExpertModeParsers
    header = "===\nMoments +02 extra\n===\n===\n===\n"
    table = "3 0\n1 1 # local\n0 1\n2 0"
    parse_rows(rows; nsite=4) = M.parse_locspin_content(header * rows; nsite)
    for suffix in ("", "\n", "\r\n")
        result = parse_rows(table * suffix)
        @test result.success
        @test [r.site for r in result.data] == [3, 1, 0, 2]
        @test sum(r.spin_value for r in result.data) == 2
    end
    @test M.parse_locspin_content(header * table).success
    @test !parse_rows(table; nsite=typemax(Cint)).success
    for bad in ("1", "-1", "5", "2.0", "2x", "0x2", "2147483648", "")
        invalid = replace(header, "+02 extra" => bad)
        @test !M.parse_locspin_content(invalid * table; nsite=4).success
    end
    for bad in ("", "  ", "# note", "not-an-index", "2", "20", "0 0", "-1 0",
                "4 0", "2 2", "2 -1", "2 1", "2 0" * " "^253)
        @test !parse_rows(replace(table, "2 0" => bad)).success
    end
    for extra in ("\n\n", "\n# comment", "\n1 1\n", "\n4 0\n")
        @test !parse_rows(table * extra).success
    end

    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        para = joinpath(dir, "modpara.def")
        flags = joinpath(dir, "locspn.def")
        write(list, "ModPara modpara.def\n")
        write(para, "Nsite 4\nNe 1\nNExUpdatePath 2\n")
        @test parse_expert_mode_files(list).modpara.nelec == 1
        @test_throws "Missing required LocSpin" parse_expert_mode_files(list; require_run_files=true)
        write(list, "LocSpin locspn.def\nModPara modpara.def\n")
        write(flags, header * table)
        @test parse_expert_mode_files(list).modpara.nlocspin == 2
        @test_throws "requires Orbital" parse_expert_mode_files(list; require_run_files=true)
        write(para, "Nsite 4\nNe 1\nNExUpdatePath 1\n")
        @test_throws "NExUpdatePath must be 2" parse_expert_mode_files(list)
        write(para, "Nsite 4\nNe 2\nNExUpdatePath 0\n")
        @test_throws "NExUpdatePath=0" parse_expert_mode_files(list)
        write(para, "Nsite 4\nNe 2\nNExUpdatePath 1\n")
        @test parse_expert_mode_files(list).modpara.nlocspin == 2
    end
end

@testset "C 1.5 numeric ModPara conversions" begin
    options = MVMCExpertModeParsers.parse_modpara_content
    result = options("""
        NVMCCalMode 0.9
        Nsite 6.75
        Nelectron 3e0
        Ncond 6.8
        RndSeed -117.9
        NDataIdxStart 3tail
        NDataQtySmp 2.3
        NExUpdatePath 1.8
        NSROptItrStep 1.29e1
        NSROptItrSmp 2.4
        NSROptCGMaxIter 53.2
        NSRCG 2.5
        NSRCGFallback 0.75
        NSRCGAbortOnFail 1e0
        RescaleSmat 1.0
        NSplitSize 1.0
        NStore .9
        NVMCWarmUp 3.99
        NVMCInterval 2.0
        NVMCSample 1.2e1
        NneuronCharge 8.5
        NBlockSize_RBMRatio 23.9
        reweight 1.5
        DSROptStaDel 2.4e-2suffix
        """)
    @test result.success
    p = result.data
    @test (p.nsite, p.nelec, p.ncond, p.rnd_seed) == (6, 3, 6, -117)
    @test (p.vmc_calc_mode, p.nex_update_path, p.n_data_idx_start, p.n_data_qty_smp) ==
          (0, 1, 3, 2)
    @test (p.nsr_opt_itr_step, p.nsr_opt_itr_smp, p.nsr_opt_cg_max_iter) == (12, 2, 53)
    @test (p.nsrcg, p.use_diag_scale, p.rescale_smat, p.nsrcg_fallback, p.nsrcg_abort_on_fail) ==
          (1, 1, 1, 0, 1)
    @test (p.nsplit_size, p.nstore_o, p.nvmc_warmup, p.nvmc_interval, p.nvmc_sample) ==
          (1, 0, 3, 2, 12)
    @test (p.nneuron_charge, p.nblock_size_rbm_ratio, p.reweight, p.dsr_opt_sta_del) ==
          (8, 16, 1, 0.024)
    @test options("Nsite 0x1.8p+2suffix").data.nsite == 6
    @test options("NStore 1e-500").data.nstore_o == 0
    @test options("NGrandCanonical 1.9\nNGCInitNelec 4.5").data.gc_init_nelec == 4
    @test options("NVMCCalMode 1e0\nNLanczosMode 1.2\nNLanczosStep 1.0\n" *
                  "NLanczosEstimatorMode 1e0\nNLanczosSupportMode 0.0").success
    for row in ("NMPTrans 1.0", "NVMCInterval 1.5", "NVMCSample 12tail", "NVMCSample 1.5",
                "NLanczosStep 1.1", "NLanczosEstimatorMode 0.1", "NLanczosSupportMode .7",
                "NSplitSize 0.1", "Nsite 1e30", "RndSeed 2147483648", "RndSeed -2147483649",
                "NStore NaN", "NSROptCGMaxIter Inf", "NSRCG bad")
        @test !options(row).success
    end
end
