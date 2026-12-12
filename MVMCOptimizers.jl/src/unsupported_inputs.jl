"""
Runtime compatibility contract for unsupported ModPara inputs.

The parser (`MVMCExpertModeParsers.jl`) still parses every ModPara field,
including ones the Julia runtime does not yet implement. The rejection of
unsupported inputs lives here, in the optimizer/runtime layer, so that the
parser stays a faithful reader of the input format and the runtime owns the
"what is actually supported" contract.
"""

"""
    validate_supported_modpara(modpara::ModParaParameters)

Reject ModPara inputs that the Julia runtime does not yet support.

Non-mutating. Called at the independent runtime entry points
(`vmc_para_opt!`, `vmc_phys_cal!`) before any optimization or physical
calculation proceeds, so unsupported runs fail fast with a clear message.

Currently rejected:

- `NSplitSize < 1` (i.e. `0` or negative): invalid value. NSplitSize is a
  process-split count and must be at least 1. Thrown as `ArgumentError`,
  matching the codebase convention for invalid parameter *values*.
- `NLanczosMode < 0` or `NLanczosMode > 2`: invalid / unknown values. Entry
  point validators below define the currently supported subset.
- the fatal SR-CG checks of C mVMC 1.4.0 `ReadDefFileNInt`
  (`readdef.c:946-976`), applied to the normalized options
  (`MVMCExpertModeParsers.normalize_sr_cg_modpara!`: `NSRCG 2` means
  `NSRCG 1` + `useDiagScale 1`): `RescaleSmat != 0` requires `NSRCG == 1`, and
  SR-CG (`NSRCG != 0`) cannot be combined with `DSROptStepDt < 0`;
- Reweighting cannot be combined with GC, guided or stabilized sampling or step 2.

`NSplitSize >= 1` and `NLanczosMode = 0/1/2` are the globally valid settings;
`NSRCG` accepts 0, 1 and 2. Entry-point-
specific validators below reject combinations that
are still unsupported for parameter optimization or physical measurement.
"""
function validate_supported_modpara(modpara::ModParaParameters)
    modpara.nex_update_path in 0:6 ||
        throw(ArgumentError("NExUpdatePath=$(modpara.nex_update_path) requires run_mvmc_150"))
    if modpara.nsplit_size < 1
        throw(
            ArgumentError(
                "NSplitSize must be >= 1; got NSplitSize = $(modpara.nsplit_size).",
            ),
        )
    end
    isfinite(modpara.lanczos_guide_eps) && modpara.lanczos_guide_eps >= 0 ||
        throw(ArgumentError("DLanczosGuideEps must be finite and nonnegative"))
    if modpara.lanczos_guide_eps > 0 &&
       (modpara.vmc_calc_mode != 1 || modpara.lanczos_mode != 1 || modpara.lanczos_step != 1)
        throw(ArgumentError("DLanczosGuideEps requires first-step Lanczos energy measurement"))
    end
    modpara.lanczos_step in (1, 2) || throw(ArgumentError("Invalid NLanczosStep"))
    if modpara.lanczos_step == 2 && (modpara.vmc_calc_mode != 1 || modpara.lanczos_mode != 1)
        throw(ArgumentError("NLanczosStep=2 requires NVMCCalMode=1 and NLanczosMode=1"))
    end
    if modpara.lanczos_mode < 0 || modpara.lanczos_mode > 2
        error(
            "NLanczosMode must be 0, 1, or 2; got NLanczosMode = " *
            "$(modpara.lanczos_mode).",
        )
    end
    # Validate the C-normalized options without mutating the caller's struct.
    sr = MVMCExpertModeParsers.normalize_sr_cg_modpara!(deepcopy(modpara))
    if sr.rescale_smat != 0 && sr.nsrcg != 1
        error(
            "error: invalid RescaleSmat configuration. RescaleSmat=1 requires " *
            "NSRCG==1, but got NSRCG=$(sr.nsrcg).",
        )
    end
    if sr.dsr_opt_step_dt < 0 && sr.nsrcg != 0
        error(
            "error: SR-CG (NSRCG=$(sr.nsrcg)) cannot be combined with " *
            "diagonalization mode (DSROptStepDt < 0). Use either DSROptStepDt > 0 " *
            "with SR-CG, or DSROptStepDt < 0 with NSRCG=0.",
        )
    end
    if sr.reweight == 1 && (sr.grand_canonical || sr.stabilized_lanczos ||
                            sr.lanczos_step == 2 || sr.lanczos_guide_eps > 0)
        throw(ArgumentError("reweight = 1 is not supported with GC, guide or stabilized sampling or NLanczosStep=2"))
    end
    return nothing
end

"""
    validate_supported_para_opt_modpara(modpara)

Validate parameter-optimization-only ModPara combinations.

`NSplitSize > 1` is supported for the direct SR solver (`NSRCG = 0`) by
splitting VMC samples inside each comm1 group. SR-CG remains restricted to
`NSplitSize = 1` until its sampled matrix-vector product is made comm1-aware.
"""
function validate_supported_para_opt_modpara(modpara::ModParaParameters)
    if modpara.lanczos_mode > 0
        error(
            "NLanczosMode > 0 is not supported for parameter optimization in " *
            "Julia-mVMC (got NLanczosMode = $(modpara.lanczos_mode)). " *
            "Use NLanczosMode = 0 for ParaOpt, or run physical measurement " *
            "with NLanczosMode = 1 or 2.",
        )
    end
    if modpara.nsplit_size > 1 && modpara.nsrcg != 0
        error(
            "NSplitSize > 1 with SR-CG is not supported: sample splitting by " *
            "NSplitSize is currently implemented only for the direct SR solver " *
            "(NSRCG = 0), got NSplitSize = $(modpara.nsplit_size), " *
            "NSRCG = $(modpara.nsrcg). Set NSRCG = 0 or NSplitSize = 1.",
        )
    end
    return nothing
end

function _has_opt_trans_derived_qp_sectors(data::ExpertModeData)
    n_qp_opt_trans = max(1, data.n_qp_opt_trans)
    return n_qp_opt_trans > 1 || length(data.opt_trans) > 1 ||
           length(data.qp_opt_trans) > 1
end

"""
    validate_supported_para_opt_data(data)

Validate parameter-optimization settings that require parsed data, not just
ModPara. `NSplitSize > 1` supports standard-projection `NQPFull > 1` when
`NQPOptTrans == 1` on sz-conserved paths; OptTrans-derived QP sectors and FSZ
standard-projection `NQPFull > 1` stay rejected with split.
"""
function validate_supported_para_opt_data(data::ExpertModeData)
    validate_real_coefficients(data)
    isempty(data.bf_params) || return validate_backflow(data)
    data.modpara.nex_update_path in 4:6 && return validate_sector(data)
    if data.modpara.grand_canonical
        isempty(data.anomalous_g) || throw(ArgumentError("AnomalousG requires NVMCCalMode=1"))
        return validate_grand_canonical(data)
    end
    validate_nbody(data)
    validate_update_weights(data)
    if data.modpara.nsplit_size > 1
        if data.i_flg_orbital_general != 0 &&
           (data.modpara.nsp_gauss_leg > 1 || abs(data.modpara.nmp_trans) > 1)
            error(
                "NSplitSize > 1 with FSZ standard-projection NQPFull > 1 " *
                "is not supported: " *
                "split standard-projection sampling currently supports " *
                "sz-conserved NQPFull > 1 paths only, got " *
                "NSplitSize = $(data.modpara.nsplit_size), " *
                "NSPGaussLeg = $(data.modpara.nsp_gauss_leg), " *
                "NMPTrans = $(data.modpara.nmp_trans). Use NSplitSize = 1 " *
                "or NSPGaussLeg = 1 and |NMPTrans| = 1 for FSZ inputs.",
            )
        end
        if _has_opt_trans_derived_qp_sectors(data)
            error(
                "NSplitSize > 1 with NQPOptTrans > 1 / OptTrans is not " *
                "supported: grouped QP-split sampling currently supports " *
                "standard-projection NQPFull only (NQPOptTrans = 1), got " *
                "NSplitSize = $(data.modpara.nsplit_size), " *
                "NQPOptTrans = $(data.n_qp_opt_trans). Use NSplitSize = 1 " *
                "for OptTrans-derived QP sectors.",
            )
        end
    end
    return nothing
end

"""
    validate_supported_phys_cal_modpara(modpara)

Validate physical-measurement-only ModPara combinations.

Physical-measurement support for `NSplitSize > 1` is scoped by parsed data:
sz-conserved Green and Lanczos paths are supported. FSZ/general-orbital
and OptTrans-derived split combinations are rejected by
`validate_supported_phys_cal_data`.
"""
function validate_supported_phys_cal_modpara(modpara::ModParaParameters)
    return nothing
end

"""
    validate_supported_phys_cal_data(data)

Validate physical-measurement settings that require parsed data.
`NSplitSize > 1` supports sz-conserved Green and Lanczos paths.
FSZ supports first-step energy measurements with transfer and diagonal terms.
"""
function validate_supported_phys_cal_data(data::ExpertModeData)
    validate_real_coefficients(data)
    isempty(data.bf_params) || return validate_backflow(data)
    data.modpara.nex_update_path in 4:6 && return validate_sector(data)
    data.modpara.grand_canonical && return validate_grand_canonical(data)
    if data.modpara.lanczos_guide_eps > 0 && (get_all_complex_flag(data) || has_rbm_terms(data))
        throw(ArgumentError("DLanczosGuideEps requires real parameters without RBM"))
    end
    data.modpara.lanczos_step == 2 && validate_lanczos2(data)
    validate_nbody(data)
    validate_update_weights(data)
    if data.modpara.nsplit_size > 1
        if data.i_flg_orbital_general != 0
            error(
                "NSplitSize > 1 is not supported for FSZ / general-orbital " *
                "PhysCal in Julia-mVMC (got NSplitSize = " *
                "$(data.modpara.nsplit_size), i_flg_orbital_general = " *
                "$(data.i_flg_orbital_general)). Current PhysCal split " *
                "support is limited to sz-conserved paths.",
            )
        end
        if _has_opt_trans_derived_qp_sectors(data)
            error(
                "NSplitSize > 1 with NQPOptTrans > 1 / OptTrans is not " *
                "supported for PhysCal in Julia-mVMC: grouped PhysCal split " *
                "currently supports standard-projection QP sectors only, got " *
                "NSplitSize = $(data.modpara.nsplit_size), " *
                "NQPOptTrans = $(data.n_qp_opt_trans). Use NSplitSize = 1 " *
                "for OptTrans-derived QP sectors.",
            )
        end
    end
    if data.modpara.lanczos_mode > 0 && data.i_flg_orbital_general != 0
        p = data.modpara
        p.lanczos_mode == 1 && p.lanczos_step == 1 && !p.stabilized_lanczos &&
            p.vmc_calc_mode == 1 && p.nex_update_path == 0 && p.nlocspin == 0 &&
            p.reweight == 0 && p.lanczos_guide_eps == 0 && p.nsp_gauss_leg == 1 &&
            isempty(data.opt_trans) && isempty(data.pair_hop_terms) &&
            isempty(data.exchange_terms) && isempty(data.inter_all_terms) ||
            error("FSZ / general-orbital Lanczos requires first-step measurement, " *
                  "NExUpdatePath=0 and a diagonal plus Transfer Hamiltonian")
        return nothing
    end
    if data.modpara.lanczos_mode > 0
        for term in data.transfer_terms
            if term.spin1 != term.spin2
                error(
                    "NLanczosMode > 0 does not support spin-flip Transfer terms " *
                    "in Julia-mVMC (site1=$(term.site1), spin1=$(term.spin1), " *
                    "site2=$(term.site2), spin2=$(term.spin2)).",
                )
            end
        end
        for term in data.inter_all_terms
            if isempty(data.ls_terms) && (term.spin0 != term.spin1 || term.spin2 != term.spin3)
                error(
                    "NLanczosMode > 0 does not support spin-changing InterAll " *
                    "terms in Julia-mVMC.",
                )
            end
        end
    end
    return nothing
end

"""
    validate_supported_para_opt_parallel_modpara(ctx, modpara)

Validate parameter-optimization settings whose MPI path has extra constraints.

`NSRCG = 1` is supported under MPI for `NSplitSize = 1`: Julia's CG
`operate_by_s!` follows C's comm0 search-vector broadcast and sampled
matrix-vector allreduce. Unsupported global ModPara combinations are rejected
by `validate_supported_modpara`.
"""
function validate_supported_para_opt_parallel_modpara(
    ctx::ParallelContext,
    modpara::ModParaParameters,
)
    validate_supported_para_opt_modpara(modpara)
    return nothing
end

# Real energy kernels discard the imaginary part of an operator coefficient.
# Density projectors also use real exponents even for complex pairing.
function validate_real_coefficients(data)
    if has_rbm_terms(data)
        data.i_flg_orbital_general == 0 ||
            throw(ArgumentError("RBM does not support orbital-general (FSZ) mode"))
        if !get_all_complex_flag(data)
            data.modpara.lanczos_mode == 0 ||
                throw(ArgumentError("Real RBM does not support Lanczos mode"))
            data.modpara.nex_update_path != 2 ||
                throw(ArgumentError("Real RBM does not support NExUpdatePath=2"))
        end
    end
    all(isreal, data.spinjastrow_params) ||
        throw(ArgumentError("SpinJastrow requires real parameters"))
    for (name, terms) in (("Gutzwiller", data.gutzwiller_terms), ("Jastrow", data.jastrow_terms))
        any(t -> t.is_complex || !isreal(t.value), terms) &&
            throw(ArgumentError("$name requires real parameters and ComplexType 0"))
    end
    # General-orbital BackFlow uses a complex local energy even with real
    # parameters. Its Lanczos estimator still requires a real Hamiltonian.
    complex_energy = !isempty(data.bf_params) && data.i_flg_orbital_general != 0 &&
                     data.modpara.lanczos_mode == 0
    if !get_all_complex_flag(data) && !complex_energy
        for (name, terms) in (("Trans", data.transfer_terms), ("InterAll", data.inter_all_terms))
            row = findfirst(t -> !isreal(t.value), terms)
            isnothing(row) || throw(ArgumentError("$name row $row has a complex coefficient for a real wave function"))
        end
    end
    return nothing
end
