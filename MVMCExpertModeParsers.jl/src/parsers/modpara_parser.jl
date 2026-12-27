"""
ModPara.def Parser

Parser for modpara.def files containing main simulation parameters.
"""

"""
    parse_modpara_def(filepath::String; antiparallel=true) -> ParseResult{ModParaParameters}

Parse modpara.def file from file path.
"""
function parse_modpara_def(filepath::String; antiparallel::Bool=true)::ParseResult{ModParaParameters}
    try
        content = read_def_file(filepath)
        return parse_modpara_content(content; antiparallel)
    catch e
        return ParseResult{ModParaParameters}(false, nothing, "Error reading file: $e", 0)
    end
end

"""
    parse_modpara_content(content::String; antiparallel=true) -> ParseResult{ModParaParameters}

Parse modpara.def content from string. Use `antiparallel=false` for general
or parallel orbitals, where C retains the legacy conversion of `2Sz`.
"""
function parse_modpara_content(content::String; antiparallel::Bool=true)::ParseResult{ModParaParameters}
    context = ParsingContext("modpara.def")
    params = ModParaParameters()

    lines = split(content, '\n')
    # NGrandCanonical may follow the spin inputs. GetInfoFromModPara
    # remembers every malformed antiparallel 2Sz, even if later overridden.
    spin_inputs = Dict{String,Tuple{Int,String,String}}()
    invalid_two_sz = 0

    for (line_num, line) in enumerate(lines)
        context.line_number = line_num
        clean_line_str = clean_line(line)

        if isempty(clean_line_str)
            continue
        end

        tokens = split(clean_line_str)
        key = lowercase(first(tokens))
        if key == "nmptrans" && (length(split(line)) != 2 || length(tokens) != 2 || strip(line) != clean_line_str)
            push!(context.errors, "Line $line_num: expected NMPTrans followed by one integer")
            continue
        end
        if key in ("outputdir", "nvmcinterval", "nvmcsample", "ngrandcanonical", "ngcinitnelec",
            "nlanczosstep", "nlanczosestimatormode", "nlanczossupportmode", "dlanczosguideeps")
            if !(length(tokens) == 2 || (length(tokens) == 3 && tokens[2] == "="))
                push!(context.errors, "Line $line_num: expected a single value for $(tokens[1])")
                continue
            end
        end
        if length(tokens) < 2 || (length(tokens) == 2 && tokens[2] == "=")
            if !(key in ("model_parameters", "vmc_cal_parameters") || all(c -> c in ('-', '='), key))
                push!(context.errors, "Line $line_num: missing value for $(tokens[1])")
            end
            continue
        end

        # Handle "param = value" format
        if length(tokens) >= 3 && tokens[2] == "="
            param_name = tokens[1]
            param_value = tokens[3]
        else
            param_name = tokens[1]
            param_value = tokens[2]
        end

        if key in ("nspgaussleg", "nspstot", "2sz")
            if key == "2sz"
                if !antiparallel && ncodeunits(line) > 255
                    # The general reader does not consume a continuation.
                    push!(context.errors, "Line $line_num: 2Sz exceeds the ModPara record size")
                elseif !exact_spin_record(line) || isnothing(tryparse(Cint, param_value; base=10))
                    invalid_two_sz = line_num
                end
            end
            spin_inputs[key] = (line_num, line, param_value)
            continue
        end
        try
            parse_modpara_parameter!(params, param_name, param_value, context)
        catch e
            push!(
                context.errors,
                "Line $line_num: Error parsing parameter '$param_name': $e",
            )
        end
    end

    for (key, (line_num, line, value)) in spin_inputs
        try
            if params.grand_canonical && (key != "2sz" || antiparallel)
                if key == "2sz" && invalid_two_sz != 0
                    push!(context.errors, "Line $invalid_two_sz: expected 2Sz followed by one C integer")
                    continue
                end
                exact_spin_record(line) || error("expected one decimal integer")
            else
                # The legacy conversion truncates finite values toward zero.
                value = string(modpara_integer(value))
            end
            parse_modpara_parameter!(params, key, value, context)
        catch e
            push!(context.errors, "Line $line_num: Error parsing parameter '$key': $e")
        end
    end
    if params.nsite > typemax(Cint) ÷ 2 || params.nelec > typemax(Cint) ÷ 2
        push!(context.errors, "2*Nsite and 2*Ne must fit in a C int")
    end
    if params.grand_canonical
        # GCProjectionWorkspaceFitsInt checks 2GR + 5G before allocation.
        r = abs(Int64(params.nmp_trans))
        if params.nsp_gauss_leg <= 0
            push!(context.errors, "GC NSPGaussLeg must be positive")
        elseif r > 0 && params.nsp_gauss_leg > typemax(Cint) ÷ (2r + 5)
            push!(context.errors, "GC NSPGaussLeg workspace exceeds int range")
        end
    end
    # C appends a slash, the head, up to 64 suffix bytes and a terminating NUL.
    dir = isempty(params.output_dir) ? "output" : params.output_dir
    if ncodeunits(dir) + 1 + max(ncodeunits(params.c_data_file_head),
                                  ncodeunits(params.c_para_file_head)) > D_FILENAME_MAX - 65
        push!(context.errors, "OutputDir and file head exceed the 191-byte prefix limit")
    end
    if params.nsplit_size > 1 && params.nsrcg != 0
        push!(context.errors, "NSplitSize > 1 with SR-CG requires NSRCG = 0")
    end
    if params.stabilized_lanczos &&
       (params.vmc_calc_mode != 1 || params.lanczos_mode != 1 || params.lanczos_guide_eps != 0)
        push!(context.errors, "NLanczosEstimatorMode=1 requires PhysCal, NLanczosMode=1 and no guide floor")
    end
    if params.lanczos_guide_eps > 0 &&
       (params.vmc_calc_mode != 1 || params.lanczos_mode != 1 || params.lanczos_step != 1)
        push!(context.errors, "DLanczosGuideEps requires PhysCal, NLanczosMode=1 and NLanczosStep=1")
    end
    # C 1.5 readdef.c:1708-1726 rejects these only for optimization. A
    # negative step count or an averaging window larger than the run would
    # otherwise reach the sampler as a no-op or a zero-padded average.
    if params.vmc_calc_mode == 0
        params.nsr_opt_itr_step >= 1 ||
            push!(context.errors, "NSROptItrStep must be positive when NVMCCalMode=0")
        if params.nsr_opt_itr_step >= 1
            (1 <= params.nsr_opt_itr_smp <= params.nsr_opt_itr_step) ||
                push!(
                    context.errors,
                    "NSROptItrSmp must satisfy 1 <= NSROptItrSmp <= NSROptItrStep when NVMCCalMode=0",
                )
        end
    end
    success = length(context.errors) == 0
    success && normalize_sr_cg_modpara!(params)
    return ParseResult{ModParaParameters}(
        success,
        success ? params : nothing,
        join(context.errors, "; "),
        context.line_number,
    )
end

# readdef.c uses fgets with a 256-byte buffer, including newline and NUL.
exact_spin_record(line) =
    ncodeunits(line) <= 254 && occursin(r"^\s*\S+\s+[+-]?[0-9]+\s*$", line)

# GetInfoFromModPara reads a numeric prefix with strtod. Many legacy
# keywords then cast to int, even when the token has a fractional part.
# Require some digits and a finite value, and let trunc detect Cint overflow.
function modpara_number(value)
    x = tryparse(Float64, value)
    if x === nothing
        # The C reader also accepts prefixes (including hexadecimal
        # ones) and floating-point underflow. Keep the original buffer
        # alive until we have checked that the conversion consumed input.
        token = String(value)
        stop = Ref{Ptr{UInt8}}()
        GC.@preserve token begin
            x = ccall(:strtod, Cdouble, (Cstring, Ref{Ptr{UInt8}}), token, stop)
            stop[] == pointer(token) && error("expected a number")
        end
    end
    isfinite(x) || error("expected a finite number")
    return x
end

modpara_integer(value) = trunc(Cint, modpara_number(value))

"""
    parse_modpara_parameter!(params::ModParaParameters, name::AbstractString, value::AbstractString, context::ParsingContext)

Parse a single parameter and update the ModParaParameters struct.
"""
function parse_modpara_parameter!(
    params::ModParaParameters,
    name::AbstractString,
    value::AbstractString,
    context::ParsingContext,
)
    # Basic system parameters
    # Match C CheckWords for every keyword. Keep values and diagnostics verbatim.
    key = lowercase(name)
    if key == "outputdir"
        params.output_dir = value
    elseif key == "nlanczosstep"
        params.lanczos_step = Int(modpara_number(value))
        params.lanczos_step in (1, 2) || error("NLanczosStep must be 1 or 2")
    elseif key == "nlanczossupportmode"
        params.lanczos_support_mode = Int(modpara_number(value))
        params.lanczos_support_mode in (0, 1) || error("NLanczosSupportMode must be 0 or 1")
    elseif key == "dlanczosguideeps"
        eps = modpara_number(value)
        eps >= 0 || error("DLanczosGuideEps must be finite and nonnegative")
        params.lanczos_guide_eps = eps
    elseif key == "ngrandcanonical"
        params.grand_canonical = Bool(modpara_integer(value))
    elseif key == "ngcinitnelec"
        params.gc_init_nelec = modpara_integer(value)
    elseif key == "nlanczosestimatormode"
        params.stabilized_lanczos = Bool(modpara_number(value))
    elseif key == "nsite"
        params.nsite = modpara_integer(value)
    elseif key in ("ne", "nelectron", "nelec")
        params.nelec = modpara_integer(value)
    elseif key in ("nlocspin", "nlocalspin")
        params.nlocspin = parse(Cint, value)
    elseif key == "ncond"
        params.ncond = modpara_integer(value)

        # Calculation modes
        # Support both "NVMCCalMode" and "VMCCalMode" (C implementation uses "NVMCCalMode")
    elseif key in ("vmccalmode", "nvmccalmode")
        params.vmc_calc_mode = modpara_integer(value)
    elseif key in ("lanczosmode", "nlanczosmode")
        params.lanczos_mode = modpara_integer(value)

        # VMC parameters
    elseif key == "nsroptitrstep"
        params.nsr_opt_itr_step = modpara_integer(value)
    elseif key == "nsroptitrsmp"
        params.nsr_opt_itr_smp = modpara_integer(value)
    elseif key == "nsroptfixsmp"
        params.nsr_opt_fix_smp = safe_parse_int(value, 1)
    elseif key == "nvmcwarmup"
        params.nvmc_warmup = modpara_integer(value)
    elseif key in ("nvmcinterval", "nvmcsample")
        number = parse(Float64, value)
        isinteger(number) && 1 <= number <= typemax(Cint) ||
            error("$name must be a positive integer in C int range")
        if key == "nvmcinterval"
            params.nvmc_interval = Int(number)
        else
            params.nvmc_sample = Int(number)
        end

        # SR parameters
    elseif key == "dsroptredcut"
        params.dsr_opt_red_cut = modpara_number(value)
    elseif key == "dsroptstadel"
        params.dsr_opt_sta_del = modpara_number(value)
    elseif key == "dsroptstepdt"
        params.dsr_opt_step_dt = modpara_number(value)
    elseif key == "dsroptcgtol"
        params.dsr_opt_cg_tol = modpara_number(value)
    elseif key == "nsroptcgmaxiter"
        params.nsr_opt_cg_max_iter = modpara_integer(value)

        # Random number generation
    elseif key == "rndseed"
        params.rnd_seed = modpara_integer(value)
    elseif key == "nsplitsize"
        params.nsplit_size = modpara_integer(value)
        params.nsplit_size >= 1 || error("NSplitSize must be positive")

        # Quantum projection
    elseif key == "nspgaussleg"
        params.nsp_gauss_leg = parse(Cint, value; base=10)
    elseif key == "nspstot"
        params.nsp_stot = parse(Cint, value; base=10)
    elseif key == "nmptrans"
        params.nmp_trans = parse(Cint, value; base = 10)
        1 <= abs(params.nmp_trans) <= typemax(Cint) ||
            error("NMPTrans must be nonzero with magnitude in C int range")
    elseif key == "2sz"
        params.two_sz = parse(Cint, value; base=10)

        # Data output
    elseif key == "ndataidxstart"
        params.n_data_idx_start = modpara_integer(value)
    elseif key == "ndataqtysmp"
        params.n_data_qty_smp = modpara_integer(value)
    elseif key == "cdatafilehead"
        params.c_data_file_head = value
    elseif key == "cparafilehead"
        params.c_para_file_head = value

        # File control
    elseif key == "nfileflushinterval"
        params.n_file_flush_interval = safe_parse_int(value, DEFAULT_N_FILE_FLUSH_INTERVAL)
    elseif key == "nstore"
        # NStoreO: 0 = normal, !=0 = store O samples for BLAS calculation
        params.nstore_o = modpara_integer(value)  # Default is 1 (from C SetDefaultValuesModPara)
    elseif key == "nsrcg"
        params.nsrcg = modpara_integer(value)
        params.nsrcg in 0:2 || error("NSRCG must be 0, 1 or 2")
    elseif key == "usediagscale"
        # C CG option: DiagScale-preconditioned CG
        params.use_diag_scale = modpara_integer(value)
    elseif key == "rescalesmat"
        # C CG option: Slater-block S-matrix rescaling before SR-CG
        params.rescale_smat = modpara_integer(value)
    elseif key == "nsrcgfallback"
        # C 1.4.0: retry a failed SR-CG solve with the other CG variant
        params.nsrcg_fallback = modpara_integer(value)
    elseif key == "nsrcgabortonfail"
        # C 1.4.0: abort on a failed SR-CG solve (default 1)
        params.nsrcg_abort_on_fail = modpara_integer(value)
    elseif key == "reweight"
        params.reweight = modpara_integer(value)

    # Complex flag
    elseif key == "complextype"
        params.complex_flag = safe_parse_int(value, DEFAULT_COMPLEX_FLAG)

        # RBM parameters
    elseif key == "nneuron"
        params.nneuron = modpara_integer(value)
    elseif key == "nneurongeneral"
        params.nneuron_general = modpara_integer(value)
    elseif key == "nneuroncharge"
        params.nneuron_charge = modpara_integer(value)
    elseif key == "nneuronspin"
        params.nneuron_spin = modpara_integer(value)
    elseif key == "nblocksize_rbmratio"
        # ReadDefFileNInt rounds positive sizes down to a multiple of eight
        # with a minimum of one block. The partition affects LogRBMRatio.
        block_size = modpara_integer(value)
        params.nblock_size_rbm_ratio = block_size > 0 ? max(8, 8 * (block_size ÷ 8)) : block_size

        # Lanczos parameters
    elseif key == "nonebodyg"
        params.n_one_body_g = safe_parse_int(value, DEFAULT_N_ONE_BODY_G)
    elseif key == "ntwobodyg"
        params.n_two_body_g = safe_parse_int(value, DEFAULT_N_TWO_BODY_G)
    elseif key == "ntwobodygex"
        params.n_two_body_g_ex = safe_parse_int(value, DEFAULT_N_TWO_BODY_G_EX)

        # Exchange update
    elseif key == "nexupdatepath"
        params.nex_update_path = modpara_integer(value)

    else
        push!(context.warnings, "Unknown parameter: $name")
    end
end

"""
    normalize_sr_cg_modpara!(params::ModParaParameters) -> ModParaParameters

Apply the SR-CG option normalization of C mVMC 1.4.0 `ReadDefFileNInt`
(`readdef.c:927-944`), in C order:

- `NSRCG 2` selects DiagScale-preconditioned CG: `useDiagScale = 1`, `NSRCG = 1`;
- `NSRCGFallback` and `NSRCGAbortOnFail` become 0/1 (`x != 0`);
- `useDiagScale` with `NSRCG != 1` is cleared (C prints "Use direct method instead").

The fatal C checks that follow (`RescaleSmat` without `NSRCG == 1`, SR-CG with a
negative `DSROptStepDt`) belong to the runtime contract in
`MVMCOptimizers.validate_supported_modpara`.
"""
function normalize_sr_cg_modpara!(params::ModParaParameters)
    if params.nsrcg == 2
        params.use_diag_scale = 1
        params.nsrcg = 1
    end
    params.nsrcg_fallback = params.nsrcg_fallback != 0 ? 1 : 0
    params.nsrcg_abort_on_fail = params.nsrcg_abort_on_fail != 0 ? 1 : 0
    if params.use_diag_scale != 0 && params.nsrcg != 1
        params.use_diag_scale = 0
    end
    return params
end
