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
- Reweighting cannot be combined with GC Lanczos, guided or stabilized sampling or step 2.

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
    # C 1.5 readdef.c:1708-1726 applies this contract only to optimization.
    # Keep the same guard at the runtime entry points so programmatic
    # ExpertModeData cannot bypass the parser.
    if modpara.vmc_calc_mode == 0
        modpara.nsr_opt_itr_step >= 1 ||
            throw(ArgumentError("NSROptItrStep must be positive when NVMCCalMode=0"))
        1 <= modpara.nsr_opt_itr_smp <= modpara.nsr_opt_itr_step ||
            throw(
                ArgumentError(
                    "NSROptItrSmp must satisfy 1 <= NSROptItrSmp <= NSROptItrStep " *
                    "when NVMCCalMode=0",
                ),
            )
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
    if sr.reweight == 1 && ((sr.grand_canonical && sr.lanczos_mode != 0) ||
                            sr.stabilized_lanczos ||
                            sr.lanczos_step == 2 || sr.lanczos_guide_eps > 0)
        throw(ArgumentError("reweight = 1 is not supported with GC Lanczos, guide or stabilized sampling or NLanczosStep=2"))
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
    # Ordinary spin-conserving SR accepts a first-step measurement
    # selector in the input. VMCMainCal gates the estimator on PhysCal.
    if modpara.lanczos_mode > 0 && (modpara.vmc_calc_mode != 0 ||
            modpara.grand_canonical || modpara.stabilized_lanczos ||
            modpara.lanczos_step != 1 || modpara.lanczos_guide_eps > 0)
        error("NLanczosMode > 0 requires ordinary fixed-number SR for parameter optimization")
    end
    return _validate_sr_split(modpara)
end

# C 1.5 checks this in readdef.c even when only measuring observables.
function _validate_sr_split(modpara::ModParaParameters)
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

"""
    validate_supported_para_opt_data(data)

Validate parameter-optimization settings that require parsed data, not just
ModPara. `NSplitSize > 1` supports multiple OptTrans sectors for both
spin-conserving and general orbitals. FSZ requires `NSPGaussLeg = 1`.
"""
function validate_supported_para_opt_data(data::ExpertModeData)
    if data.modpara.lanczos_mode > 0 && (data.i_flg_orbital_general != 0 || !isempty(data.bf_params))
        error("NLanczosMode > 0 is invalid for FSZ or BackFlow parameter optimization")
    end
    validate_real_coefficients(data)
    isempty(data.bf_params) || return validate_backflow(data)
    data.modpara.nex_update_path in 4:6 && return validate_sector(data)
    if data.modpara.grand_canonical
        isempty(data.anomalous_g) || throw(ArgumentError("AnomalousG requires NVMCCalMode=1"))
        return validate_grand_canonical(data)
    end
    validate_nbody(data)
    validate_update_weights(data)
    if data.modpara.nsplit_size > 1 && data.i_flg_orbital_general != 0 &&
       data.modpara.nsp_gauss_leg > 1
        error("NSplitSize > 1 with FSZ spin projection is not supported " *
              "(NSPGaussLeg = $(data.modpara.nsp_gauss_leg), " *
              "NMPTrans = $(data.modpara.nmp_trans)). Use NSPGaussLeg = 1.")
    end
    return nothing
end

"""
    validate_supported_phys_cal_modpara(modpara)

Validate physical-measurement-only ModPara combinations.

Physical-measurement support for `NSplitSize > 1` is scoped by parsed data:
Green measurements and Lanczos paths (first-step energy only for FSZ) are supported.
Unsupported projection and Lanczos combinations are rejected by
`validate_supported_phys_cal_data`.
"""
function validate_supported_phys_cal_modpara(modpara::ModParaParameters)
    return _validate_sr_split(modpara)
end

"""
    validate_supported_phys_cal_data(data)

Validate physical-measurement settings that require parsed data.
`NSplitSize > 1` supports sz-conserved Green and Lanczos paths.
FSZ supports first-step energy measurements with transfer and diagonal terms.
"""
function validate_supported_phys_cal_data(data::ExpertModeData)
    validate_real_coefficients(data)
    # FSZ restrictions also apply to the specialized sector and BackFlow paths.
    if data.i_flg_orbital_general != 0 && data.modpara.lanczos_mode > 0 &&
       (data.modpara.nex_update_path != 0 || !isempty(data.opt_trans))
        throw(ArgumentError("FSZ Lanczos requires NExUpdatePath=0 and no OptTrans"))
    end
    isempty(data.bf_params) || return validate_backflow(data)
    data.modpara.nex_update_path in 4:6 && return validate_sector(data)
    data.modpara.grand_canonical && return validate_grand_canonical(data)
    if data.modpara.lanczos_guide_eps > 0 && (get_all_complex_flag(data) || has_rbm_terms(data))
        throw(ArgumentError("DLanczosGuideEps requires real parameters without RBM"))
    end
    data.modpara.lanczos_step == 2 && validate_lanczos2(data)
    validate_nbody(data)
    validate_update_weights(data)
    if data.modpara.nsplit_size > 1 && data.i_flg_orbital_general != 0 &&
       data.modpara.nsp_gauss_leg > 1
        error("NSplitSize > 1 for FSZ / general-orbital PhysCal requires NSPGaussLeg = 1.")
    end
    if data.modpara.lanczos_mode > 0 && data.i_flg_orbital_general != 0
        p = data.modpara
        p.lanczos_mode == 1 && p.lanczos_step == 1 && !p.stabilized_lanczos &&
            p.vmc_calc_mode == 1 && p.nex_update_path == 0 && p.nlocspin == 0 &&
            p.reweight == 0 && p.lanczos_guide_eps == 0 && p.nsp_gauss_leg == 1 &&
            isempty(data.twist) && isempty(data.nbody_inter_all) &&
            isempty(data.opt_trans) && isempty(data.pair_hop_terms) &&
            isempty(data.exchange_terms) && isempty(data.inter_all_terms) ||
            error("FSZ / general-orbital Lanczos requires first-step measurement, " *
                  "NExUpdatePath=0, no OptTrans or Twist, and a diagonal plus Transfer Hamiltonian")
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
    MVMCExpertModeParsers.validate_interall_spins(data)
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
