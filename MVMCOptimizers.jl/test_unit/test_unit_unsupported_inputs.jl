using Test
using MVMCOptimizers
using MVMCExpertModeParsers:
    ExpertModeData, GreenTwoExTerm, InterAllTerm, ModParaParameters, TransferTerm

# Capture the showerror text of whatever `f()` throws.
# Returns (threw::Bool, message::String). Used so the contract asserts on the
# error *message* (the stable contract) rather than the concrete exception
# type (see design review finding A2).
function capture_error_message(f)
    try
        f()
        return (false, "")
    catch err
        return (true, sprint(showerror, err))
    end
end

@testset "unit/unsupported_inputs: NSplitSize contract" begin
    # NSplitSize = 1 remains accepted for both serial and MPI sample-parallel
    # runs: the global validator is a no-op returning `nothing`.
    @testset "NSplitSize = 1 is accepted" begin
        modpara = ModParaParameters(nsplit_size = 1)
        @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
    end

    @testset "NSplitSize > 1 is accepted for direct para-opt" begin
        modpara = ModParaParameters(nsplit_size = 2, nsrcg = 0)
        @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        @test MVMCOptimizers.validate_supported_para_opt_modpara(modpara) === nothing
        @test MVMCOptimizers.validate_supported_para_opt_parallel_modpara(
            serial_context(),
            modpara,
        ) === nothing
    end

    @testset "NSplitSize > 1 with SR-CG is rejected for para-opt" begin
        modpara = ModParaParameters(nsplit_size = 2, nsrcg = 1)
        @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        threw, msg = capture_error_message(
            () -> MVMCOptimizers.validate_supported_para_opt_modpara(modpara),
        )
        @test threw
        @test occursin("NSplitSize > 1 with SR-CG", msg)
        @test occursin("NSRCG = 1", msg)
    end

    @testset "NSplitSize > 1 is accepted for sz-conserved PhysCal normal Green" begin
        modpara = ModParaParameters(nsplit_size = 2)
        @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        @test MVMCOptimizers.validate_supported_phys_cal_modpara(modpara) === nothing

        data = ExpertModeData()
        data.modpara.nsplit_size = 2
        data.modpara.lanczos_mode = 0
        data.i_flg_orbital_general = 0
        @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing
    end

    @testset "NSplitSize > 1 accepts standard-projection NQPFull > 1" begin
        spin_data = ExpertModeData()
        spin_data.modpara.nsplit_size = 2
        spin_data.modpara.nsp_gauss_leg = 2
        spin_data.modpara.nmp_trans = 1
        spin_data.n_qp_opt_trans = 1
        spin_data.i_flg_orbital_general = 0
        @test MVMCOptimizers.validate_supported_para_opt_data(spin_data) === nothing

        momentum_data = ExpertModeData()
        momentum_data.modpara.nsplit_size = 2
        momentum_data.modpara.nsp_gauss_leg = 1
        momentum_data.modpara.nmp_trans = 4
        momentum_data.n_qp_opt_trans = 1
        momentum_data.i_flg_orbital_general = 0
        @test MVMCOptimizers.validate_supported_para_opt_data(momentum_data) === nothing

        trivial_opttrans_data = ExpertModeData()
        trivial_opttrans_data.modpara.nsplit_size = 2
        trivial_opttrans_data.modpara.nsp_gauss_leg = 8
        trivial_opttrans_data.modpara.nmp_trans = -1
        trivial_opttrans_data.n_qp_opt_trans = 1
        trivial_opttrans_data.i_flg_orbital_general = 0
        trivial_opttrans_data.opt_trans = ComplexF64[1.0 + 0.0im]
        trivial_opttrans_data.qp_opt_trans = [[0]]
        @test MVMCOptimizers.validate_supported_para_opt_data(trivial_opttrans_data) ===
              nothing
    end

    @testset "NSplitSize > 1 supports OptTrans in direct SR and FSZ" begin
        data = ExpertModeData()
        data.modpara.nsplit_size = 2
        data.modpara.nsp_gauss_leg = 1
        data.modpara.nmp_trans = 1
        data.n_qp_opt_trans = 2
        data.opt_trans = ComplexF64[1.0 + 0.0im, 0.5 + 0.0im]
        data.qp_opt_trans = [[0], [0]]
        @test MVMCOptimizers.validate_supported_para_opt_data(data) === nothing

        data.i_flg_orbital_general = 1
        @test MVMCOptimizers.validate_supported_para_opt_data(data) === nothing
        @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing
    end

    @testset "NSplitSize > 1 supports OptTrans in spin-conserving Green measurements" begin
        trivial = ExpertModeData()
        trivial.modpara.nsplit_size = 2
        trivial.modpara.lanczos_mode = 0
        trivial.i_flg_orbital_general = 0
        trivial.n_qp_opt_trans = 1
        trivial.opt_trans = ComplexF64[1.0 + 0.0im]
        trivial.qp_opt_trans = [[0]]
        @test MVMCOptimizers.validate_supported_phys_cal_data(trivial) === nothing

        data = ExpertModeData()
        data.modpara.nsplit_size = 2
        data.modpara.lanczos_mode = 0
        data.i_flg_orbital_general = 0
        data.n_qp_opt_trans = 2
        data.opt_trans = ComplexF64[1.0 + 0.0im, 0.5 + 0.0im]
        data.qp_opt_trans = [[0], [0]]
        @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing

        for mode in (1, 2)
            data.modpara.lanczos_mode = mode
            @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing
        end
    end

    @testset "NSplitSize > 1 rejects unsupported PhysCal split scopes" begin
        fsz_data = ExpertModeData()
        fsz_data.modpara.nsplit_size = 2
        fsz_data.modpara.lanczos_mode = 0
        fsz_data.i_flg_orbital_general = 1
        fsz_data.modpara.nsp_gauss_leg = 2
        fsz_data.green_two_ex_terms = [GreenTwoExTerm(0, 0, 1, 0, 2, 1, 3, 1)]
        threw, msg = capture_error_message(
            () -> MVMCOptimizers.validate_supported_phys_cal_data(fsz_data),
        )
        @test threw
        @test occursin("NSplitSize > 1", msg)
        @test occursin("FSZ / general-orbital", msg)
        @test occursin("PhysCal", msg)

        lanczos_data = ExpertModeData()
        lanczos_data.modpara.nsplit_size = 2
        lanczos_data.i_flg_orbital_general = 0
        for mode in (1, 2)
            lanczos_data.modpara.lanczos_mode = mode
            @test MVMCOptimizers.validate_supported_phys_cal_data(lanczos_data) === nothing
        end
    end

    @testset "FSZ split accepts translations and rejects spin projection" begin
        for (nsp, nmp) in ((2, 1), (1, 2), (1, -2))
            data = ExpertModeData()
            data.modpara.nsplit_size = 2
            data.modpara.nsp_gauss_leg = nsp
            data.modpara.nmp_trans = nmp
            data.n_qp_opt_trans = 1
            data.i_flg_orbital_general = 1

            if nsp == 1
                @test MVMCOptimizers.validate_supported_para_opt_data(data) === nothing
                @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing
                continue
            end
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_para_opt_data(data),
            )
            @test threw
            @test occursin(
                "NSplitSize > 1 with FSZ spin projection",
                msg,
            )
            @test occursin("NSPGaussLeg = $nsp", msg)
            @test occursin("NMPTrans = $nmp", msg)
        end
    end

    # NSplitSize < 1 (0 or negative) is an invalid value: a process-split
    # count must be at least 1. Rejected distinctly from the grouped-MPI
    # case (it is an invalid value, not a missing feature).
    @testset "NSplitSize <= 0 is rejected as an invalid value" begin
        for bad in (0, -1)
            modpara = ModParaParameters(nsplit_size = bad)
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_modpara(modpara),
            )
            @test threw
            @test occursin(">= 1", msg)
            # It must not be mislabeled as an unsupported feature combination.
            @test !occursin("NSplitSize > 1 with", msg)
        end
    end

    # Unsupported combinations are enforced at the independent runtime entry
    # points before any optimization or physical calculation proceeds. A default
    # ExpertModeData is enough because the guards run before input-dependent
    # state construction.
    @testset "entry points enforce the contract" begin
        para_data = ExpertModeData()
        para_data.modpara.nsplit_size = 3
        para_data.modpara.nsrcg = 1
        threw, msg = capture_error_message(() -> vmc_para_opt!(para_data))
        @test threw
        @test occursin("NSplitSize > 1 with SR-CG", msg)

        phys_data = ExpertModeData()
        phys_data.modpara.vmc_calc_mode = 1
        phys_data.modpara.nsplit_size = 3
        for cg in (1, 2)
            phys_data.modpara.nsrcg = cg
            threw, msg = capture_error_message(() -> vmc_phys_cal!(phys_data))
            @test threw
            @test occursin("NSplitSize > 1 with SR-CG", msg)
        end
        phys_data.modpara.nsrcg = 0
        phys_data.modpara.nsp_gauss_leg = 2
        phys_data.i_flg_orbital_general = 1
        threw, msg = capture_error_message(() -> vmc_phys_cal!(phys_data))
        @test threw
        @test occursin("NSplitSize > 1", msg)
        @test occursin("FSZ / general-orbital", msg)
    end
end

@testset "unit/unsupported_inputs: optimization step contract (C 1.5)" begin
    @testset "programmatic ModPara cannot bypass the parser" begin
        for (step, sample, label) in (
            (0, 1, "NSROptItrStep must be positive"),
            (-1, 1, "NSROptItrStep must be positive"),
            (10, 0, "NSROptItrSmp must satisfy"),
            (10, 11, "NSROptItrSmp must satisfy"),
        )
            modpara = ModParaParameters(
                vmc_calc_mode = 0,
                nsr_opt_itr_step = step,
                nsr_opt_itr_smp = sample,
            )
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_modpara(modpara),
            )
            @test threw
            @test occursin(label, msg)
        end
        for (step, sample) in ((10, 1), (10, 10))
            modpara = ModParaParameters(
                vmc_calc_mode = 0,
                nsr_opt_itr_step = step,
                nsr_opt_itr_smp = sample,
            )
            @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        end
        # C readdef.c only applies the contract to optimization.
        modpara = ModParaParameters(
            vmc_calc_mode = 1,
            nsr_opt_itr_step = 0,
            nsr_opt_itr_smp = 0,
        )
        @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
    end
end

@testset "unit/unsupported_inputs: SR-CG option contract (C 1.4.0)" begin
    @testset "direct, CG and DiagScale CG solvers are accepted" begin
        for modpara in (
            ModParaParameters(nsrcg = 0),
            ModParaParameters(nsrcg = 1),
            ModParaParameters(nsrcg = 2),                       # DiagScale CG
            ModParaParameters(nsrcg = 1, use_diag_scale = 1),
            ModParaParameters(nsrcg = 0, use_diag_scale = 1),   # cleared, direct SR
            ModParaParameters(nsrcg = 1, rescale_smat = 1),
            ModParaParameters(nsrcg = 2, rescale_smat = 1),     # NSRCG 2 -> 1
            ModParaParameters(nsrcg = 1, nsrcg_fallback = 1, nsrcg_abort_on_fail = 0),
            ModParaParameters(nsrcg = 0, dsr_opt_step_dt = -0.01),
            ModParaParameters(reweight = 1, grand_canonical = true),
            ModParaParameters(reweight = 2),                    # only 1 enables C reweighting
        )
            @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        end
        # Validation is non-mutating.
        modpara = ModParaParameters(nsrcg = 2)
        MVMCOptimizers.validate_supported_modpara(modpara)
        @test modpara.nsrcg == 2 && modpara.use_diag_scale == 0
    end

    @testset "C 1.4.0 ReadDefFileNInt fatal checks" begin
        for (modpara, label) in (
            (ModParaParameters(nsrcg = 0, rescale_smat = 1),
             "RescaleSmat=1 requires NSRCG==1, but got NSRCG=0"),
            (ModParaParameters(nsrcg = 3, rescale_smat = 1),
             "RescaleSmat=1 requires NSRCG==1, but got NSRCG=3"),
            (ModParaParameters(nsrcg = 1, dsr_opt_step_dt = -0.01),
             "SR-CG (NSRCG=1) cannot be combined with diagonalization mode"),
            (ModParaParameters(nsrcg = 2, dsr_opt_step_dt = -0.01),
             "SR-CG (NSRCG=1) cannot be combined with diagonalization mode"),
            (ModParaParameters(reweight = 1, grand_canonical = true, lanczos_mode = 1), "reweight = 1 is not supported"),
        )
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_modpara(modpara),
            )
            @test threw
            @test occursin(label, msg)
        end
    end

    @testset "entry points normalize NSRCG 2 and enforce the contract" begin
        data = ExpertModeData()
        data.modpara.nsrcg = 0
        data.modpara.rescale_smat = 1
        threw, msg = capture_error_message(() -> vmc_para_opt!(data))
        @test threw
        @test occursin("RescaleSmat=1 requires NSRCG==1", msg)
        @test MVMCOptimizers.MVMCExpertModeParsers.normalize_sr_cg_modpara!(
            ModParaParameters(nsrcg = 2)).use_diag_scale == 1
    end
end

@testset "unit/unsupported_inputs: DoublonHolon complex flag participates in all-complex" begin
    data = ExpertModeData()
    data.doublon_holon_2site_complex = true
    @test MVMCOptimizers.get_all_complex_flag(data)
end

@testset "unit/unsupported_inputs: NLanczosMode contract" begin
    @testset "NLanczosMode = 0/1/2 are globally valid values" begin
        for mode in (0, 1, 2)
            modpara = ModParaParameters(lanczos_mode = mode)
            @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
        end
    end

    @testset "unknown NLanczosMode values are rejected globally" begin
        for bad in (-1, 3)
            modpara = ModParaParameters(lanczos_mode = bad)
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_modpara(modpara),
            )
            @test threw
            @test occursin("NLanczosMode must be 0, 1, or 2", msg)
        end
    end

    @testset "NLanczosMode = 1/2 are accepted for sz-conserved PhysCal" begin
        for mode in (1, 2)
            modpara = ModParaParameters(lanczos_mode = mode)
            @test MVMCOptimizers.validate_supported_modpara(modpara) === nothing
            @test MVMCOptimizers.validate_supported_phys_cal_modpara(modpara) === nothing
            data = ExpertModeData()
            data.modpara.lanczos_mode = mode
            @test MVMCOptimizers.validate_supported_phys_cal_data(data) === nothing
        end
    end

    @testset "First-step measurement selectors in ordinary SR" begin
        for mode in (1, 2)
            data = ExpertModeData()
            data.modpara.lanczos_mode = mode
            @test MVMCOptimizers.validate_supported_para_opt_modpara(data.modpara) === nothing
            @test MVMCOptimizers.validate_supported_para_opt_data(data) === nothing
            @test data.modpara.lanczos_mode == mode
            data.modpara.grand_canonical = true
            @test_throws "NLanczosMode" MVMCOptimizers.validate_supported_para_opt_modpara(data.modpara)
            data.modpara.grand_canonical = false
            data.i_flg_orbital_general = 1
            @test_throws "FSZ" MVMCOptimizers.validate_supported_para_opt_data(data)
        end
    end

    @testset "FSZ/general-orbital Lanczos is rejected for PhysCal" begin
        for mode in (1, 2)
            data = ExpertModeData()
            data.modpara.lanczos_mode = mode
            data.i_flg_orbital_general = 1
            data.green_two_ex_terms = [GreenTwoExTerm(0, 0, 1, 0, 2, 1, 3, 1)]
            threw, msg = capture_error_message(
                () -> MVMCOptimizers.validate_supported_phys_cal_data(data),
            )
            @test threw
            @test occursin("FSZ / general-orbital", msg)
        end
    end

    @testset "spin-changing Lanczos rejects use mode-independent wording" begin
        transfer_data = ExpertModeData()
        transfer_data.modpara.lanczos_mode = 2
        transfer_data.transfer_terms = [TransferTerm(0, 0, 1, 1, 1.0 + 0.0im)]
        threw, msg = capture_error_message(
            () -> MVMCOptimizers.validate_supported_phys_cal_data(transfer_data),
        )
        @test threw
        @test occursin("spin-flip Transfer", msg)
        @test !occursin("R1", msg)

        interall_data = ExpertModeData()
        interall_data.modpara.lanczos_mode = 2
        interall_data.inter_all_terms = [InterAllTerm(0, 0, 1, 1, 2, 0, 3, 0, 1.0 + 0.0im, false)]
        threw, msg = capture_error_message(
            () -> MVMCOptimizers.validate_supported_phys_cal_data(interall_data),
        )
        @test threw
        @test occursin("spin-changing InterAll", msg)
        @test !occursin("R1", msg)
    end

    @testset "entry points enforce the Lanczos contract" begin
        para_data = ExpertModeData()
        para_data.modpara.lanczos_mode = 1
        para_data.i_flg_orbital_general = 1
        threw, msg = capture_error_message(() -> vmc_para_opt!(para_data))
        @test threw
        @test occursin("NLanczosMode > 0", msg)
        @test occursin("parameter optimization", msg)

        phys_data = ExpertModeData()
        phys_data.modpara.lanczos_mode = 2
        phys_data.i_flg_orbital_general = 1
        threw, msg = capture_error_message(() -> vmc_phys_cal!(phys_data))
        @test threw
        @test occursin("FSZ / general-orbital", msg)
    end
end

@testset "Sample reweighting uses the stored log probability" begin
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite=2, nelec=1, reweight=1)
    @test MVMCOptimizers.validate_supported_modpara(data.modpara) === nothing
    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 0, 1, 2, false, false)
    num = [1, 0, 0, 1]
    MVMCOptimizers.save_log_weight!(state, 0, log(2.0), Int[], num, data)
    MVMCOptimizers.save_log_weight!(state, 1, log(4.0)+0.1im, Int[], num, data)
    @test MVMCOptimizers.sample_reweight(state, 0, 4im, Int[], num, data) ≈ 4
    @test MVMCOptimizers.sample_reweight(state, 1, 2.0, Int[], num, data) ≈ 0.25
end

@testset "Unsupported phases are diagnosed before sampling" begin
    data = ExpertModeData()
    data.transfer_terms = [TransferTerm(0, 0, 1, 0, 1.0 + 0.1im)]
    @test_throws "Trans row 1" MVMCOptimizers.validate_supported_phys_cal_data(data)
    empty!(data.transfer_terms)
    data.inter_all_terms = [InterAllTerm(0, 0, 1, 0, 2, 0, 3, 0, 1.0 + 0.1im, false)]
    @test_throws "InterAll row 1" MVMCOptimizers.validate_supported_para_opt_data(data)
    empty!(data.inter_all_terms)
    data.gutzwiller_terms = [MVMCOptimizers.MVMCExpertModeParsers.GutzwillerTerm(0, 1.0 + 0.1im, false)]
    @test_throws "Gutzwiller" MVMCOptimizers.validate_supported_phys_cal_data(data)
    empty!(data.gutzwiller_terms)
    data.jastrow_terms = [MVMCOptimizers.MVMCExpertModeParsers.JastrowTerm(0, 1, 1.0 + 0.0im, true)]
    @test_throws "Jastrow" MVMCOptimizers.validate_supported_para_opt_data(data)
end

@testset "C 1.5 Expert declarations in optimization and measurement" begin
    data = ExpertModeData()
    data.modpara.nsite = 4
    data.modpara.nelec = 1
    data.modpara.two_sz = 0
    data.modpara.nsp_gauss_leg = 1
    data.rbm_declared_widths = ntuple(i -> Int(i == 6), 9)
    checks = (MVMCOptimizers.validate_supported_para_opt_data,
              MVMCOptimizers.validate_supported_phys_cal_data)
    # A GeneralRBM_HiddenLayer header with no mapping rows cannot bypass
    # the restrictions on t-J, doublon-only and general-orbital inputs.
    for check in checks
        for path in 4:6
            data.modpara.nex_update_path = path
            @test_throws ArgumentError check(data)
        end
        data.modpara.nex_update_path = 0
        data.i_flg_orbital_general = 1
        @test_throws ArgumentError check(data)
        data.i_flg_orbital_general = 0
    end
    data.rbm_declared_widths = nothing
    data.inter_all_terms = [InterAllTerm(0, 0, 0, 1, 1, 1, 1, 0, 1.0 + 0im, false)]
    data.i_flg_orbital_general = 1
    for check in checks
        data.modpara.two_sz = 2
        @test_throws ArgumentError check(data)
        data.modpara.two_sz = -1
        @test isnothing(check(data))
    end
    # Grand-canonical antiparallel pairing delegates conservation of the
    # entire product to the dedicated grand-canonical validator.
    data.i_flg_orbital_general = 0
    data.modpara.two_sz = 0
    data.modpara.grand_canonical = true
    @test isnothing(MVMCOptimizers.validate_real_coefficients(data))
end
