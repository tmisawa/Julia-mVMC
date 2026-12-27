"""
MVMCExpertModeParsers.jl

A Julia package for parsing and generating mVMC Expert Mode definition files.

This package provides comprehensive functionality for:
- Parsing .def files from mVMC Expert Mode
- Generating .def files for mVMC Expert Mode
- Validating parameter consistency
- Converting between different data formats

Based on the C reference implementation in mVMC.
"""

module MVMCExpertModeParsers

# Standard library imports
using Printf
using Dates
using Random
using Printf
using SFMT

# Include type definitions
include("types/expert_types.jl")

# Include utilities
include("utils/constants.jl")
include("utils/file_utils.jl")
include("utils/validation.jl")
include("utils/retained_parameters.jl")
include("utils/parameter_init.jl")
include("utils/read_input_parameters.jl")
include("utils/qp_weight.jl")
include("utils/opt_flag_utils.jl")
include("utils/orbital_qptrans_utils.jl")

# Include parsers
include("parsers/modpara_parser.jl")
include("parsers/locspin_parser.jl")
include("parsers/trans_parser.jl")
include("parsers/coulomb_parser.jl")
include("parsers/hund_parser.jl")
include("parsers/exchange_parser.jl")
include("parsers/pairhop_parser.jl")
include("parsers/interall_parser.jl")
include("parsers/operators.jl")
include("parsers/twist.jl")
include("parsers/backflow.jl")
include("parsers/gutzwiller_parser.jl")
include("parsers/jastrow_parser.jl")
include("parsers/orbital_parser.jl")
include("parsers/green_parser.jl")
include("parsers/qptrans_parser.jl")
include("parsers/rbm_parser.jl")
include("parsers/doublon_holon_parser.jl")
include("standard/StandardMode.jl")
using .StandardMode: generate_standard_inputs
export generate_standard_inputs

# Export main parsing function
export parse_expert_mode_files

# Export quantum projection weight functions
export init_qp_weight!
export update_qp_weight!

# Normalize every namelist pass, including the CLI and In* overlays. The
# definition headers (in particular NQPTrans) have their own spelling rules.
const _required_keys = Set((
    "SpinJastrow", "InSpinJastrow", "Gutzwiller", "Jastrow",
    "TransSym", "QPTrans", "OptTrans", "ModPara", "InUpdateWeight", "LocSpin",
    "Orbital", "OrbitalAntiParallel", "OrbitalParallel", "OrbitalGeneral",
    "Trans", "InterAll", "OneBodyG", "TwoBodyG", "TwoBodyGEx", "NBodyG",
    "NBodyInterAll", "AnomalousG", "AnomalousTerm", "CoulombIntra", "CoulombInter",
    "Hund", "Exchange", "PairHop", "Lattice", "Twist", "DH2", "DH4",
    "DoublonHolon2Site", "DoublonHolon4Site",
))
# The nine active RBM definitions use the corresponding In* keyword
# without its prefix. A listed layer must be opened even with zero rows.
for key in keys(MVMC_KEYWORDS)
    startswith(key, "In") && occursin("RBM_", key) && push!(_required_keys, key[3:end])
end
const _namelist_keys = let
    names = union(keys(MVMC_KEYWORDS), _required_keys, ("BF", "BFRange", "LsTrans", "LsInterAll"))
    Dict(lowercase(name) => name for name in names)
end

"""
    parse_expert_mode_files(namelist_path::String; opt_trans=nothing, require_run_files=false) -> ExpertModeData

Parse all Expert Mode files referenced by a `namelist.def` file. The
base directory for relative `.def` paths is derived from
`dirname(abspath(namelist_path))` automatically.

# Arguments
- `namelist_path`: Path to the `namelist.def` file (relative or absolute).
- `opt_trans`: Require (`true`) or ignore (`false`) the OptTrans definition.
  By default, use it when present.
- `require_run_files`: Require ModPara and LocSpin as in the VMC entry points.
  The default also accepts definition fragments.

# Returns
- `ExpertModeData`: Complete Expert Mode data structure.

# Example
```julia
data = parse_expert_mode_files("inputs/namelist.def")
```
"""
function parse_expert_mode_files(
    namelist_path::String; opt_trans::Union{Nothing,Bool}=nothing, require_run_files::Bool=false,
)::ExpertModeData
    base_dir = dirname(abspath(namelist_path))

    data = ExpertModeData()
    file_list = parse_namelist_content(read_def_file(namelist_path))
    # File fragments are useful for inspecting isolated definitions. A VMC
    # calculation requires both files, even for a purely itinerant model.
    if require_run_files
        for key in ("ModPara", "LocSpin")
            any(pair -> first(pair) == key, file_list) || error("Missing required $key definition")
        end
    end
    if opt_trans === true && !any(pair -> first(pair) == "OptTrans", file_list)
        error("OptTrans mode requires an OptTrans definition in the namelist")
    end
    # OrbitalParallel is built on top of the parsed anti-parallel block.
    order_error = _orbital_file_order_error(file_list)
    order_error === nothing || error(order_error)

    # Read ModPara first for site validation. Preserve orbital block order.
    # Lattice is needed to precompute the phases, even when Twist is listed first.
    sort!(file_list; by = pair -> first(pair) == "ModPara" ? 0 : first(pair) == "Lattice" ? 1 : 2)
    ls_files = Set{String}()
    bf_files = Dict{String,String}()
    spin_file = nothing
    antiparallel = !any(pair -> first(pair) in ("OrbitalGeneral", "OrbitalParallel"), file_list)
    gc_anti = false
    gc_orbital_path = nothing
    for (name, file_path) in file_list
        key = lowercase(name)
        if key in ("bf","bfrange")
            haskey(bf_files,key) && error("Duplicate $name")
            bf_files[key] = joinpath(base_dir,file_path)
            continue
        elseif key in ("lstrans", "lsinterall")
            key in ls_files && error("Duplicate $name")
            push!(ls_files,key)
            kind = key == "lstrans" ? "Trans" : "InterAll"
            append!(data.ls_terms,read_operator_rows(joinpath(base_dir,file_path),kind,data.modpara.nsite))
            continue
        end
        file_type = name
        full_path = joinpath(base_dir, file_path)
        # C checks the namelist entries even if the declared count is zero.
        if file_type in ("AnomalousTerm", "AnomalousG")
            data.modpara.grand_canonical || error("$file_type requires NGrandCanonical=1")
            if file_type == "AnomalousG" && data.modpara.vmc_calc_mode != 1
                error("AnomalousG requires NVMCCalMode=1")
            end
        end
        if gc_anti && file_type in ("Orbital", "OrbitalAntiParallel")
            isnothing(gc_orbital_path) || error("Duplicate GC anti-parallel orbital definitions")
            gc_orbital_path = full_path
            continue
        end
        if file_type == "SpinJastrow"
            isnothing(spin_file) || error("Duplicate SpinJastrow")
            spin_file = full_path
            continue
        end
        if !validate_file_exists(full_path)
            file_type in _required_keys &&
                error("Required $file_type file not found: $full_path")
            @warn "File not found: $full_path"
            continue
        end
        # C opens listed files but only reads the optional projection
        # table when the CLI was given -o.
        opt_trans === false && file_type == "OptTrans" && continue
        try
            parse_file_by_type!(data, file_type, full_path; antiparallel)
            if file_type == "ModPara" && data.modpara.grand_canonical && antiparallel
                gc_anti = true
                # GCAntiReadHeader indexes the full spin-orbital matrix by C int.
                0 < data.modpara.nsite <= isqrt(typemax(Cint)) ÷ 2 ||
                    error("GC anti-parallel pairing requires 0 < Nsite and (2*Nsite)^2 <= INT_MAX")
            end
        catch e
            file_type in _required_keys &&
                error("Error parsing required $file_type file $full_path: $(sprint(showerror, e))")
            @warn "Error parsing $file_type file $full_path: $e"
        end
    end

    if !isempty(ls_files)
        p = data.modpara
        !isempty(data.ls_terms) && !p.grand_canonical && p.stabilized_lanczos &&
            p.lanczos_step==1 && p.nex_update_path==0 && isempty(bf_files) ||
            error("Independent Lanczos requires a nonempty operator and canonical stabilized step 1")
    end
    length(bf_files)==1 && error("Both BFRange and BF are required")
    bf_flags = isempty(bf_files) ? Int[] :
        read_backflow(bf_files["bfrange"],bf_files["bf"],data)
    # Apply flags after resolving all projection-family offsets.
    isnothing(spin_file) || read_spinjastrow!(data, spin_file)
    # C rejects incompatible spin projection before reading the pair block.
    if data.modpara.grand_canonical && data.modpara.nsp_gauss_leg > 1 &&
       !isempty(data.spinjastrow_params)
        error("GC spin projection does not support SpinJastrow")
    end
    set_dh_opt_flags!(data)
    apply_rbm_opt_flags_from_files!(data, file_list, base_dir)
    if isnothing(gc_orbital_path)
        apply_orbital_opt_flags_from_files!(data, file_list, base_dir)
    else
        gc_orbitals = read_gc_antiparallel!(data, gc_orbital_path)
        set_orbital_opt_flags!(data, gc_orbitals.flags; orbital_complex=gc_orbitals.is_complex)
    end
    set_opt_trans_opt_flags!(data)
    apply_bf_flags!(data,bf_flags)
    judge_orbital_mode!(data)
    # C readdef.c normalizes general orbitals before sizing the projection tables.
    if data.i_flg_orbital_general != 0 && data.modpara.nsp_gauss_leg > 1
        data.modpara.grand_canonical && error("GC spin projection requires anti-parallel pairing")
        data.modpara.lanczos_mode == 0 || error("FSZ Lanczos requires input NSPGaussLeg <= 1")
        @warn "General orbitals do not support spin projection. Setting NSPGaussLeg to 1."
        data.modpara.nsp_gauss_leg = 1
    end
    isempty(data.orbital_terms) || build_orbital_sgn_matrix!(data)

    if data.modpara.grand_canonical
        p = data.modpara
        -1 <= p.gc_init_nelec <= 2p.nsite || error("NGCInitNelec outside physical range")
        p.nlocspin == 0 && p.nex_update_path == 0 && p.nsrcg == 0 ||
            error("Grand canonical sampling requires itinerant electrons, NExUpdatePath=0 and direct SR")
        isempty(data.orbital_terms) && error("Grand canonical sampling needs a pairing function")
        p.two_sz == (data.i_flg_orbital_general == 0 ? 0 : -1) ||
            error("Grand canonical pairing requires 2Sz=0 for antiparallel or -1 for general orbitals")
        # Allocate capacity for all spin orbitals. The chain carries its own particle count.
        p.nelec = p.nsite
    elseif data.modpara.ncond != -1
        total = data.modpara.nlocspin + data.modpara.ncond
        data.modpara.ncond >= 0 && iseven(total) ||
            error("NCond must be nonnegative and NLocalSpin + NCond must be even")
        data.modpara.nelec = total ÷ 2
    end
    # Standalone file fragments can be parsed without a ModPara record.
    if any(pair -> first(pair) == "ModPara", file_list)
        p = data.modpara
        validate_interall_spins(data)
        # Like readdef.c, check the complete OptFlag array, including orbitals
        # and correlation factors. The BackFlow coefficients alone may be fixed.
        if p.vmc_calc_mode == 0 && data.i_flg_orbital_general != 0 &&
           !isempty(data.bf_params) && !any(data.optimization_flags)
            error("BackFlow FSZ optimization requires at least one optimized variational parameter")
        end
        if !p.grand_canonical
            p.nelec > 0 || error("Ne must be positive when NGrandCanonical=0")
            if !isempty(data.locspin_terms)
                spin_error = local_spin_error(p)
                isnothing(spin_error) || error(spin_error)
            end
            0 <= 2p.nelec - p.nlocspin <= 2*(p.nsite - p.nlocspin) ||
                error("Ncond must be between 0 and 2*(Nsite-NLocalSpin)")
        end
        if (!isempty(data.orbital_terms) || p.nmp_trans != 0) && isempty(data.qp_trans)
            error("TransSym with NQPTrans > 0 is required")
        end
    end
    if !isempty(data.twist)
        isempty(data.bf_params) || error("BackFlow does not support Twist")
        if data.modpara.stabilized_lanczos ||
           (data.i_flg_orbital_general != 0 && data.modpara.lanczos_mode > 0)
            error("Twist is unavailable in stabilized or general-orbital Lanczos runs")
        end
    end
    read_input_parameters!(data, namelist_path; strict = true)
    return data
end

"""
    _orbital_file_order_error(file_list) -> Union{String, Nothing}

Return an error message if `OrbitalParallel` is listed before `Orbital` /
`OrbitalAntiParallel` in the namelist, otherwise `nothing`. The single-pass
parser offsets the parallel orbital block by the anti-parallel `NArrayAP`, so the
anti-parallel block must be parsed first. A pure-parallel system (no anti-parallel
file) is valid (`NArrayAP == 0`).
"""
function _orbital_file_order_error(file_list::Vector{Tuple{String,String}})
    parallel_pos = nothing
    anti_pos = nothing
    for (i, (file_type, _)) in enumerate(file_list)
        if file_type == "OrbitalParallel" && parallel_pos === nothing
            parallel_pos = i
        elseif (file_type == "Orbital" || file_type == "OrbitalAntiParallel") &&
               anti_pos === nothing
            anti_pos = i
        end
    end
    if parallel_pos !== nothing && anti_pos !== nothing && parallel_pos < anti_pos
        return "OrbitalParallel must be listed after Orbital/OrbitalAntiParallel in " *
               "namelist.def: the anti-parallel block defines the NArrayAP offset " *
               "for the parallel orbital block"
    end
    return nothing
end

function apply_orbital_opt_flags_from_files!(
    data::ExpertModeData,
    file_list::Vector{Tuple{String,String}},
    base_dir::String,
)
    orbital_opt_flags = Dict{Int,Int}()
    n_orbital_anti_parallel = 0
    orbital_complex_sum = 0

    for (file_type, file_path) in file_list
        if !(
            file_type == "Orbital" ||
            file_type == "OrbitalAntiParallel" ||
            file_type == "OrbitalParallel" ||
            file_type == "OrbitalGeneral"
        )
            continue
        end

        full_path = joinpath(base_dir, file_path)
        validate_file_exists(full_path) || continue

        # This pass only needs the header declarations and the trailing
        # two-column OptFlag records. Parse them directly instead of running the
        # full orbital-term parser (16k site-pair lines on L=128) and reading the
        # file a second time for the header.
        content = read(full_path, String)
        lines = split(content, '\n')
        length(lines) >= 2 || continue
        header_tokens = split(clean_line(lines[2]))
        has_header = length(header_tokens) >= 2 && startswith(header_tokens[1], "NOrbital")
        has_header || continue   # legacy headerless orbital.def has no OptFlag section
        header_count = safe_parse_int(header_tokens[2], 0)

        orbital_complex_sum += _index_complex_flag(lines)

        # Record NArrayAP from the header (C's iNOrbitalAntiParallel) before the
        # opt-flag emptiness check, so the parallel opt-flag offset below is
        # correct even when the anti-parallel file carries no opt flags.
        if file_type == "Orbital" || file_type == "OrbitalAntiParallel"
            n_orbital_anti_parallel = header_count
        end

        # The OptFlag records are the trailing two-column lines. Walk from the
        # end instead of splitting all 16k site-pair lines; stop at the first
        # three-column row. Empty/comment lines are skipped.
        opt_flags = Dict{Int,Int}()
        remaining = header_count
        for line_num in length(lines):-1:6
            remaining <= 0 && break
            clean_line_str = clean_line(lines[line_num])
            isempty(clean_line_str) && continue
            tokens = split(clean_line_str)
            length(tokens) == 2 || break
            idx = safe_parse_int(tokens[1], -1)
            opt_flag = safe_parse_int(tokens[2], 0)
            idx >= 0 && (opt_flags[idx] = opt_flag)
            remaining -= 1
        end

        isempty(opt_flags) && continue

        if file_type == "Orbital" || file_type == "OrbitalAntiParallel"
            for (idx, opt) in opt_flags
                orbital_opt_flags[idx] = opt
            end
        elseif file_type == "OrbitalParallel"
            for (idx, opt) in opt_flags
                orbital_opt_flags[n_orbital_anti_parallel+2*idx] = opt
                orbital_opt_flags[n_orbital_anti_parallel+2*idx+1] = opt
            end
        elseif file_type == "OrbitalGeneral"
            for (idx, opt) in opt_flags
                orbital_opt_flags[idx] = opt
            end
        end
    end

    set_orbital_opt_flags!(data, orbital_opt_flags; orbital_complex = orbital_complex_sum > 0)
end

function apply_rbm_opt_flags_from_files!(
    data::ExpertModeData,
    file_list::Vector{Tuple{String, String}},
    base_dir::String,
)
    rbm_files = Dict{String, String}()
    for (file_type, file_path) in file_list
        if startswith(file_type, "ChargeRBM_") || startswith(file_type, "SpinRBM_") || startswith(file_type, "GeneralRBM_")
            full_path = joinpath(base_dir, file_path)
            if validate_file_exists(full_path)
                rbm_files[file_type] = full_path
            end
        end
    end
    isempty(rbm_files) && return

    # Keep this order aligned with RETAINED_RBM_FAMILIES and the C restart vector.
    sections = (
        ("ChargeRBM_PhysLayer", parse_charge_rbm_phys_layer_content_extended),
        ("SpinRBM_PhysLayer", parse_spin_rbm_phys_layer_content_extended),
        ("GeneralRBM_PhysLayer", parse_general_rbm_phys_layer_content_extended),
        ("ChargeRBM_HiddenLayer", parse_charge_rbm_hidden_layer_content_extended),
        ("SpinRBM_HiddenLayer", parse_spin_rbm_hidden_layer_content_extended),
        ("GeneralRBM_HiddenLayer", parse_general_rbm_hidden_layer_content_extended),
        ("ChargeRBM_PhysHidden", parse_charge_rbm_phys_hidden_content_extended),
        ("SpinRBM_PhysHidden", parse_spin_rbm_phys_hidden_content_extended),
        ("GeneralRBM_PhysHidden", parse_general_rbm_phys_hidden_content_extended),
    )
    widths = rbm_section_sizes(data)
    offset = projection_layout(data).n_proj
    for (i, (file_type, parser)) in enumerate(sections)
        if haskey(rbm_files, file_type)
            r = parser(read_def_file(rbm_files[file_type]))
            r.success || error("Error parsing $file_type: $(r.error_message)")
            widths[i] <= r.n_rbm_idx || error("$file_type index exceeds header count")
            widths = Base.setindex(widths, r.n_rbm_idx, i)
            data.rbm_declared_widths = widths
            set_rbm_opt_flags!(data, r.opt_flags, offset; is_complex = r.is_complex_flag)
        end
        offset += widths[i]
    end
end

"""
    judge_orbital_mode!(data::ExpertModeData)

Judge orbital mode based on which orbital files are present.
Equivalent to C's JudgeOrbitalMode() function.

Sets i_flg_orbital_general based on:
- If OrbitalGeneral file exists: i_flg_orbital_general = 1
- If both OrbitalAntiParallel and OrbitalParallel exist: i_flg_orbital_general = 1
- Otherwise: i_flg_orbital_general = 0 (sz conserved)
"""
function judge_orbital_mode!(data::ExpertModeData)
    # C implementation logic:
    # if (iFlgOrbitalGeneral == 1) {
    #   if (iFlgOrbitalAP == 0 && iFlgOrbitalP == 0) { //(1, 0, 0)
    #     iret = 0;
    #   } else { //(1, 1, 0) or (1, 0, 1) or (1, 1, 1)
    #     iret = -1;  // Error: multiple definition
    #   }
    # } else {
    #   if (iFlgOrbitalAP == 1) {
    #     if (iFlgOrbitalP == 1) { //(0, 1, 1)
    #       iFlgOrbitalGeneral = 1;
    #       iret = 0;
    #     } else { //(0, 1, 0)
    #       iret = 0;
    #     }
    #   } else { // (0, 0, 0) or (0, 0, 1)
    #     iret = -2;  // Error: no orbital file
    #   }
    # }

    if data.i_flg_orbital_general == 1
        # OrbitalGeneral is already set
        if data.i_flg_orbital_anti_parallel == 1 || data.i_flg_orbital_parallel == 1
            @warn "Multiple definition of Orbital files: OrbitalGeneral conflicts with OrbitalAntiParallel/OrbitalParallel"
        end
    else
        # Check if both OrbitalAntiParallel and OrbitalParallel exist
        if data.i_flg_orbital_anti_parallel == 1 && data.i_flg_orbital_parallel == 1
            # Both exist: set to general mode
            data.i_flg_orbital_general = 1
        elseif data.i_flg_orbital_anti_parallel == 0 && data.i_flg_orbital_parallel == 0
            # No orbital files: this is an error in C, but we'll just keep it as 0
            # (sz conserved mode, but no orbital terms)
        end
    end
end

"""
    parse_file_by_type!(data::ExpertModeData, file_type::String, file_path::String)

Parse a specific file type and update the ExpertModeData.
"""
function parse_file_by_type!(data::ExpertModeData, file_type::String, file_path::String;
                             antiparallel::Bool=true)
    if file_type == "ModPara"
        result = parse_modpara_def(file_path; antiparallel)
        result.success || error(result.error_message)
        data.modpara = result.data
    elseif file_type == "LocSpin"
        nsite = data.modpara.nsite == 0 ? nothing : data.modpara.nsite
        result = parse_locspin_def(file_path; nsite)
        result.success || error(result.error_message)
        data.locspin_terms = result.data
        data.modpara.nlocspin = sum(term.spin_value for term in result.data)
    elseif file_type == "Lattice"
        read_lattice!(data, file_path)
    elseif file_type == "Twist"
        read_twist!(data, file_path)
    elseif file_type == "InUpdateWeight"
        data.update_weights = read_update_weights(file_path)
    elseif file_type == "AnomalousTerm"
        data.anomalous_terms = read_anomalous(file_path, true, data.modpara.nsite)
    elseif file_type == "AnomalousG"
        data.anomalous_g = read_anomalous(file_path, false, data.modpara.nsite)
    elseif file_type == "NBodyG"
        data.nbody_g = read_operator_rows(file_path, file_type, data.modpara.nsite)
    elseif file_type == "NBodyInterAll"
        data.nbody_inter_all = read_operator_rows(file_path, file_type, data.modpara.nsite)
    elseif file_type == "Trans"
        terms = read_operator_rows(file_path, file_type, data.modpara.nsite)
        data.transfer_terms = [TransferTerm(only(t.factors)..., t.value) for t in terms]
    elseif file_type == "CoulombIntra"
        data.coulomb_intra_terms = read_interaction_rows(
            file_path, file_type, data.modpara.nsite, CoulombIntraTerm,
        )
    elseif file_type == "CoulombInter"
        data.coulomb_inter_terms = read_interaction_rows(
            file_path, file_type, data.modpara.nsite, CoulombInterTerm,
        )
    elseif file_type == "Hund"
        data.hund_terms = read_interaction_rows(file_path, file_type, data.modpara.nsite, HundTerm)
    elseif file_type == "Exchange"
        data.exchange_terms = read_interaction_rows(
            file_path, file_type, data.modpara.nsite, ExchangeTerm,
        )
    elseif file_type == "PairHop"
        data.pair_hop_terms = read_interaction_rows(
            file_path, file_type, data.modpara.nsite, PairHopTerm,
        )
    elseif file_type == "InterAll"
        terms = read_operator_rows(file_path, file_type, data.modpara.nsite)
        data.inter_all_terms = [InterAllTerm(t.factors[1]..., t.factors[2]..., t.value, abs(imag(t.value)) > 1e-14) for t in terms]
    elseif file_type == "Gutzwiller"
        # Use extended parser to get site->idx mapping
        content = read_def_file(file_path)
        extended_result = parse_gutzwiller_content_extended(content)
        extended_result.success || error(extended_result.error_message)
        extended_result.is_complex_flag && error("Gutzwiller requires ComplexType 0")
        data.gutzwiller_terms = extended_result.terms
        data.n_gutzwiller_idx = extended_result.n_gutzwiller_idx
        # Build gutzwiller_idx array from site_idx_map
        if !isempty(extended_result.site_idx_map)
            max_site = maximum(keys(extended_result.site_idx_map))
            data.gutzwiller_idx = zeros(Int, max_site + 1)
            for (site, idx) in extended_result.site_idx_map
                data.gutzwiller_idx[site+1] = idx  # 1-based indexing for Julia array
            end
        end
        set_projection_opt_flags!(
            data,
            extended_result.opt_flags,
            Dict{Int, Int}();
            gutzwiller_is_complex = extended_result.is_complex_flag,
        )
    elseif file_type == "Jastrow"
        if data.modpara.nsite > 0
            fast = parse_jastrow_def_fast(file_path, data.modpara.nsite)
            if fast !== nothing
                extended_result, jidx = fast
                extended_result.is_complex_flag && error("Jastrow requires ComplexType 0")
                data.jastrow_terms = extended_result.terms
                data.n_jastrow_idx = extended_result.n_jastrow_idx
                data.jastrow_idx = jidx
                set_projection_opt_flags!(
                    data,
                    Dict{Int,Int}(),
                    extended_result.opt_flags;
                    jastrow_is_complex = extended_result.is_complex_flag,
                )
                return
            end
        end
        content = read_def_file(file_path)
        extended_result = parse_jastrow_content_extended(content)
        extended_result.success || error(extended_result.error_message)
        extended_result.is_complex_flag && error("Jastrow requires ComplexType 0")
        data.jastrow_terms = extended_result.terms
        data.n_jastrow_idx = extended_result.n_jastrow_idx
        # Build JastrowIdx matrix for C-compatible projection calculations
        nsite = data.modpara.nsite
        if nsite > 0
            # C 1.4.0 GetInfoJastrow: strict, symmetric table (throws).
            data.jastrow_idx = jastrow_idx_matrix_c_contract(
                content, nsite, extended_result.n_jastrow_idx)
            data.n_jastrow_idx = extended_result.n_jastrow_idx
        end
        set_projection_opt_flags!(
            data,
            Dict{Int, Int}(),
            extended_result.opt_flags;
            jastrow_is_complex = extended_result.is_complex_flag,
        )
    elseif file_type == "Orbital"
        fast_orb = parse_orbital_def_fast(file_path, data.modpara.nsite)
        result, opt_flags, anti_count = fast_orb === nothing ?
            parse_orbital_def(file_path) : fast_orb
        if result.success
            data.orbital_terms = result.data
            # C implementation: KWOrbital sets iFlgOrbitalAntiParallel = 1
            data.i_flg_orbital_anti_parallel = 1
            # NOTE: build_orbital_sgn_matrix! is called after judge_orbital_mode!
            # to ensure correct matrix size for FSZ mode.
            # Use the header declared count (C's iNOrbitalAntiParallel), not
            # max(idx)+1, so unreferenced trailing parameters still reserve slots.
            if anti_count > 0
                data.modpara.n_orbital_idx = anti_count
                data.n_orbital_anti_parallel = anti_count  # NArrayAP
            end
        end
    elseif file_type == "OrbitalAntiParallel"
        fast_orb = parse_orbital_def_fast(file_path, data.modpara.nsite)
        result, opt_flags, anti_count = fast_orb === nothing ?
            parse_orbital_def(file_path) : fast_orb
        if result.success
            data.orbital_terms = result.data
            data.i_flg_orbital_anti_parallel = 1
            # NOTE: build_orbital_sgn_matrix! is called after judge_orbital_mode!
            # Use the header declared count (C's iNOrbitalAntiParallel).
            if anti_count > 0
                data.modpara.n_orbital_idx = anti_count
                data.n_orbital_anti_parallel = anti_count  # NArrayAP
            end
        end
    elseif file_type == "OrbitalParallel"
        fast_orb = parse_orbital_def_fast(file_path, data.modpara.nsite)
        result, opt_flags, parallel_count = fast_orb === nothing ?
            parse_orbital_def(file_path) : fast_orb
        if result.success
            # C implementation: OrbitalParallel indices are interleaved for up-up and down-down
            # See readdef.c GetInfoOrbitalParallel (lines 2608-2620):
            #   for (spn_i = 0; spn_i < 2; spn_i++) {
            #     fij = NArrayAP + 2 * fij_org + spn_i;
            #     Array[all_i][all_j] = fij;
            #   }
            # So indices are: [NArrayAP + 2*0 = up0, NArrayAP + 2*0 + 1 = down0,
            #                  NArrayAP + 2*1 = up1, NArrayAP + 2*1 + 1 = down1, ...]

            # NArrayAP is the anti-parallel parameter count recorded by the
            # preceding Orbital/OrbitalAntiParallel parse (0 for a pure-parallel
            # system). C reads OrbitalParallel after the anti-parallel block;
            # the namelist order is enforced by parse_expert_mode_files.
            n_orbital_anti_parallel = data.n_orbital_anti_parallel

            # Create interleaved parallel orbital terms matching C implementation
            for term in result.data
                fij_org = term.idx  # Original index from the file (0-based)

                # up-up orbital term: fij = NArrayAP + 2 * fij_org
                offset_idx_up = n_orbital_anti_parallel + 2 * fij_org
                term_up = OrbitalTerm(
                    term.site1,
                    term.site2,
                    offset_idx_up,
                    term.value,
                    term.is_complex,
                    term.sign,
                )
                push!(data.orbital_terms, term_up)

                # down-down orbital term: fij = NArrayAP + 2 * fij_org + 1
                offset_idx_down = n_orbital_anti_parallel + 2 * fij_org + 1
                term_down = OrbitalTerm(
                    term.site1,
                    term.site2,
                    offset_idx_down,
                    term.value,
                    term.is_complex,
                    term.sign,
                )
                push!(data.orbital_terms, term_down)
            end

            data.i_flg_orbital_parallel = 1
            # Total parameter count = NArrayAP + 2*iNOrbitalParallel (header count),
            # matching C readdef.c (bufInt[IdxNOrbit] += 2*iNOrbitalParallel).
            data.modpara.n_orbital_idx = n_orbital_anti_parallel + 2 * parallel_count
        end
    elseif file_type == "OrbitalGeneral"
        data.orbital_terms, data.modpara.n_orbital_idx =
            read_general_orbitals(file_path, data.modpara.nsite, data.modpara.nmp_trans < 0)
        data.i_flg_orbital_general = 1
    elseif file_type == "OneBodyG"
        terms = read_operator_rows(file_path, file_type, data.modpara.nsite)
        data.green_one_terms = [_one_body(t) for t in terms]
    elseif file_type == "TwoBodyG"
        terms = read_operator_rows(file_path, file_type, data.modpara.nsite)
        data.green_two_terms = [_two_body(t) for t in terms]
    elseif file_type == "TwoBodyGEx"
        if data.modpara.nsite > 0
            read_operator_rows(file_path, file_type, data.modpara.nsite)
        end
        result = parse_green_two_ex_def(file_path)
        if result.success
            data.green_two_ex_terms = result.data
        else
            # Fatal: a present-but-unparseable factored definition must never
            # degrade silently into an empty list (spec Finding 4).
            error("Failed to parse TwoBodyGEx file '$file_path': $(result.error_message)")
        end
    elseif file_type == "QPTrans"
        result = parse_qptrans_def(file_path)
        if result.success
            data.qptrans_terms = result.data
        end
    elseif file_type == "TransSym"
        build_qp_trans_mappings!(data, file_path)
    elseif file_type == "OptTrans"
        parse_opttrans_def!(data, file_path)
    elseif file_type == "ChargeRBM_PhysLayer"
        result = parse_charge_rbm_phys_layer_def(file_path)
        if result.success
            data.charge_rbm_phys_layer_terms = result.data
        end
    elseif file_type == "SpinRBM_PhysLayer"
        result = parse_spin_rbm_phys_layer_def(file_path)
        if result.success
            data.spin_rbm_phys_layer_terms = result.data
        end
    elseif file_type == "GeneralRBM_PhysLayer"
        result = parse_general_rbm_phys_layer_def(file_path)
        if result.success
            data.general_rbm_phys_layer_terms = result.data
        end
    elseif file_type == "ChargeRBM_HiddenLayer"
        result = parse_charge_rbm_hidden_layer_def(file_path)
        if result.success
            data.charge_rbm_hidden_layer_terms = result.data
        end
    elseif file_type == "SpinRBM_HiddenLayer"
        result = parse_spin_rbm_hidden_layer_def(file_path)
        if result.success
            data.spin_rbm_hidden_layer_terms = result.data
        end
    elseif file_type == "GeneralRBM_HiddenLayer"
        result = parse_general_rbm_hidden_layer_def(file_path)
        if result.success
            data.general_rbm_hidden_layer_terms = result.data
        end
    elseif file_type == "ChargeRBM_PhysHidden"
        result = parse_charge_rbm_phys_hidden_def(file_path)
        if result.success
            data.charge_rbm_phys_hidden_terms = result.data
        end
    elseif file_type == "SpinRBM_PhysHidden"
        result = parse_spin_rbm_phys_hidden_def(file_path)
        if result.success
            data.spin_rbm_phys_hidden_terms = result.data
        end
    elseif file_type == "GeneralRBM_PhysHidden"
        result = parse_general_rbm_phys_hidden_def(file_path)
        if result.success
            data.general_rbm_phys_hidden_terms = result.data
        end
    elseif file_type == "DH2" || file_type == "DoublonHolon2Site"
        result = parse_doublon_holon_2site_def(file_path, data.modpara.nsite)
        if result.success
            data.doublon_holon_2site_indices = result.data.indices
            data.doublon_holon_2site_opt_flags = result.data.opt_flags
            data.doublon_holon_2site_complex = result.data.is_complex
            data.doublon_holon_2site_params = fill(0.0 + 0.0im, length(result.data.opt_flags))
        else
            error("Failed to parse DH2 file '$file_path': $(result.error_message)")
        end
    elseif file_type == "DH4" || file_type == "DoublonHolon4Site"
        result = parse_doublon_holon_4site_def(file_path, data.modpara.nsite)
        if result.success
            data.doublon_holon_4site_indices = result.data.indices
            data.doublon_holon_4site_opt_flags = result.data.opt_flags
            data.doublon_holon_4site_complex = result.data.is_complex
            data.doublon_holon_4site_params = fill(0.0 + 0.0im, length(result.data.opt_flags))
        else
            error("Failed to parse DH4 file '$file_path': $(result.error_message)")
        end
    end
end

end # module
