using MVMCExpertModeParsers:
    count_opt_trans_parameters,
    count_orbital_parameters,
    count_rbm_parameters,
    projection_layout

"""
    _load_para_triples!(data::ExpertModeData, text::AbstractString)
        -> (ok::Bool, n_consumed::Int, reason::String)

Shared core for the optimized-parameter file layout used by both
`read_initial_def!` (warn+false on problems) and `read_opt_para_file!`
(error on problems). Parses mVMC's `zqp_opt.dat` / `initial.def` record
(C 1.5.0 triplet layout):

- 6 leading floats (energy diagnostics) skipped;
- `NProj` triples `(real, imag, gradient)` for the projection block:
  Gutzwiller, Jastrow, SpinJastrow, DH2, then DH4;
- `NRBM` triples for RBM parameters, section order matching C:
  Charge/Spin/General PhysLayer, Charge/Spin/General HiddenLayer, then
  Charge/Spin/General PhysHidden;
- BackFlow triples after the RBM block when present.
- `NSlater` triples for orbital parameters, scattered into `orbital_terms`
  via each term's `idx`;
- `NOptTrans` triples for `OptTrans` when `opttrans.def` is active.

Validate-before-commit: on any problem returns `(false, 0, reason)` and
leaves `data` untouched. On success commits and returns
`(true, n_proj + n_rbm + length(data.bf_params) + n_slater + n_opt_trans, "")`. Non-numeric tokens are reported as a stable
reason (not a raw `ArgumentError`) so strict callers can test for them.
"""
function _load_para_triples!(data::ExpertModeData, text::AbstractString)
    n_rbm = count_rbm_parameters(data)

    layout = projection_layout(data)
    n_proj = layout.n_proj
    n_slater = count_orbital_parameters(data)
    n_opt_trans = count_opt_trans_parameters(data)
    n_para = n_proj + n_rbm + length(data.bf_params) + n_slater + n_opt_trans
    expected_floats = 6 + 3 * n_para

    # Like C ReadInitParameter, allow one record to span lines, and use the
    # final complete record of a history. Validate every record before
    # applying the last one, so a broken history leaves data untouched.
    values = Vector{Float64}(undef, expected_floats)
    field = 0
    complete = false
    for (row, line) in enumerate(eachsplit(text, '\n'))
        occursin('\0', line) && return (false, 0, "expected a text restart record at line $row")
        tokens = split(line)
        extra = field + length(tokens) - expected_floats
        if extra > 0
            reason = n_opt_trans == 0 && extra % 3 == 0 ?
                "OptTrans-style block of $(extra ÷ 3) triples but OptTrans is not active" :
                "$extra trailing floats after a complete restart record"
            return (false, 0, "$reason at line $row")
        end
        for tok in tokens
            field += 1
            v = tryparse(Float64, tok)
            v === nothing && return (false, 0, "non-numeric token '$tok' at line $row field $field")
            if field > 6 && field % 3 != 0
                isfinite(v) || return (false, 0, "non-finite token '$tok' at line $row field $field")
                if field % 3 == 2 && !iszero(v)
                    idx = (field - 8) ÷ 3
                    if idx < layout.dh2_offset
                        name = idx < layout.n_gutzwiller ? "Gutzwiller[$idx]" :
                            idx < layout.spinjastrow_offset ? "Jastrow[$(idx-layout.jastrow_offset)]" :
                            "SpinJastrow[$(idx-layout.spinjastrow_offset)]"
                        return (false, 0, "$name requires a zero imaginary part at line $row")
                    end
                end
            end
            values[field] = v
        end
        if field == expected_floats
            complete = true
            field = 0
        end
    end
    if field != 0 || !complete
        return (false, 0, "too short: got $field floats, expected $expected_floats in restart record")
    end

    # ── Commit phase: validation passed, now mutate `data`. ──────────────
    dense = ComplexF64[ComplexF64(values[i], values[i+1]) for i in 7:3:expected_floats]
    unpack_parameters!(data, dense)

    return (true, n_para, "")
end

"""
    read_initial_def!(data::ExpertModeData, initial_path::AbstractString) -> Bool

Overwrite the variational parameters in `data` with values stored in
`initial_path` (mVMC's `initial.def` format).

The C-mVMC test driver invokes the optimiser with
`vmc.out -s StdFace.def initial.def`, where `initial.def` is generated from a
prior `zqp_opt.dat` plus a Python `random.uniform(-0.01, 0.01)` perturbation
(see `mVMC/test/python/data/<Model>/AddRand.py`). To reproduce that reference
output bit-for-bit from Julia, the same starting parameters must be loaded
*after* `init_parameter!` (which seeds parameters from the SFMT RNG without
the parser-side sync wrap) and *before* `read_input_parameters!` overlays
any `In*.def` files, matching C's order in `vmcmain.c:264-272`
(`InitParameter` → `ReadInitParameter` → `ReadInputParameters`).

Layout of each whitespace-separated record. Wrapped records are accepted
and the last complete record is applied after the whole file is validated.
1. 6 leading floats are skipped (energy diagnostics written by C).
2. NProj triples `(real, imag, gradient)` for the projection block
   (`Gutzwiller | Jastrow | SpinJastrow | DH2 | DH4`).
3. NRBM triples for RBM (only when FlagRBM > 0).
4. BackFlow triples (when present).
5. NSlater triples for orbital parameters; values are scattered into
   `data.orbital_terms` via each term's `idx`.
6. NOptTrans triples for OptTrans (`FlagOptTrans > 0`).

Returns `true` on success, `false` on a recoverable problem (missing file,
file too short for the parameter count, or malformed trailing data).
On `false` an `@warn` is emitted **and `data` is left
untouched** — all validation runs before any mutation, so a refused load
never leaves a partial overlay behind. The caller (e.g.
`run_para_opt_from_namelist`) decides whether to abort or continue.
"""
function read_initial_def!(data::ExpertModeData, initial_path::AbstractString)
    if !isfile(initial_path)
        @warn "initial.def not found" path=initial_path
        return false
    end
    ok, _, reason = _load_para_triples!(data, read(initial_path, String))
    if !ok
        @warn "read_initial_def!: $reason; refusing to apply initial.def" path=initial_path
        return false
    end
    return true
end

"""
    read_opt_para_file!(data::ExpertModeData, opt_para_path::AbstractString) -> Int

Strict, non-perturbing loader for a committed C `zqp_opt.dat` (the optimized
variational parameters), for the PhysCal reference gate. Same 6+triples layout
as [`read_initial_def!`](@ref) (see [`_load_para_triples!`](@ref)), but built for
a deterministic gate rather than an optional warm-start overlay:

- **Fails hard** (`error`) instead of `@warn`+`false` on a missing file, a
  non-numeric token, a non-finite parameter, or a malformed record. As in C,
  skipped energy and uncertainty fields may contain `NaN` or `Inf`.
- **Returns the number of parameters consumed** (`n_proj + n_rbm + length(data.bf_params) + n_slater + n_opt_trans`) so the
  caller can assert the fixed parameters were actually applied; errors if zero.
- Does **not** perturb (the C test driver's `random.uniform` perturbation is
  external), so a committed unperturbed `zqp_opt.dat` loads verbatim.

Scope is the C 1.5.0 triplet layout for projection + RBM + BackFlow + Slater models,
with optional OptTrans tail when `opttrans.def` is active; the
legacy C 1.4.0 `NSROptItrSmp == 1` "pairs" layout is rejected.
"""
function read_opt_para_file!(data::ExpertModeData, opt_para_path::AbstractString)::Int
    isfile(opt_para_path) ||
        error("read_opt_para_file!: file not found: $opt_para_path")
    ok, n_consumed, reason = _load_para_triples!(data, read(opt_para_path, String))
    ok || error("read_opt_para_file!: $reason (path: $opt_para_path)")
    n_consumed > 0 ||
        error("read_opt_para_file!: no parameters consumed (no Gutzwiller/Jastrow/Slater terms) from $opt_para_path")
    return n_consumed
end

"""Identify the UHF density matrix written by StdFace in Wannier90 mode."""
function is_uhf_initial_guess(path)
    open(path) do io
        (eof(io) || peek(io) != UInt8('=')) && return false
        occursin(r"^=+$", strip(readline(io))) || return false
        return occursin(r"^NInitialGuess\s+[0-9]+$", strip(readline(io)))
    end
end
