# The non-FSZ diagnostics follow the particle labels of each measured
# configuration, including repeated visits. Keep their perturbed orbitals,
# recomputations and Green probes separate from the live sampler and timers.
function bf_dump_cache(::Type{K}, data; bare = false, bf_path = :canonical) where {K}
    d = deepcopy(data)
    L = d.modpara.nsite
    nq = length(d.qp_weights.qp_full_weight)
    bare && empty!(d.bf_params)
    if bare && d.i_flg_orbital_general != 0
        state = VMCOptimizationState(L, d.modpara.nelec, 0, 0, nq, 1, true, true)
        update_slater_elm_fsz!(d, state)
        return GrandCanonicalCache(K, d, state)
    end
    state = (slater_matrix = (slater_elm = zeros(ComplexF64, nq*(2L)^2),),
             electron_config = (counter = Int[],))
    # A finite-difference probe also perturbs real parameters along the
    # imaginary axis. Keep the measurement workspace complex in both modes.
    result = GrandCanonicalCache(K, d, state; bf_path, complex_pair = true)
    if bare
        index, sign, orbitals = build_orbital_idx_sgn_matrices(d)
        trans, phase = canonical_translations(d)
        _update_slater_elm_fcmp_kernel!(
            result.slater, L, 1, nq, 1, index, sign, orbitals, trans, phase,
            [collect(0:(L-1))], [ones(Int, L)], d.qp_weights,
        )
    end
    return result
end

function bf_antiparallel_dumps(cache::GrandCanonicalCache{K}, ctx) where {K}
    identity = get(ENV, "MVMC_BF_IDENTITY_DUMP", "")
    diff = get(ENV, "MVMC_BF_DIFF_DUMP", "")
    fd = get(ENV, "MVMC_BF_FD_DUMP", "")
    green1 = get(ENV, "MVMC_BF_GREEN1_DUMP", "")
    green2 = isempty(cache.data.green_two_terms) ? "" : get(ENV, "MVMC_BF_GREEN2_DUMP", "")
    component = get(ENV, "MVMC_BF_NBODY_COMPONENT_DUMP", "")
    green = !isempty(green1) || !isempty(green2)
    isempty(identity) && isempty(diff) && isempty(fd) && isempty(component) && !green && return nothing
    _, limit = split_loop(cache.data.modpara.nvmc_sample, 0, ctx.size1)
    bare = isempty(identity) && isempty(diff) ? nothing : bf_dump_cache(K, cache.data; bare = true)
    dressed = bf_dump_cache(K, cache.data)
    legacy = cache.backflow.updates !== nothing
    path = legacy ? :legacy : :canonical
    probe = green ? bf_dump_cache(K, cache.data; bf_path = path) : nothing
    return (; identity, diff, fd, green1, green2, component, limit, bare, dressed, legacy, probe, ctx)
end

function bf_write_dump(write_sample, path, sample)
    io = try
        open(path, sample == 0 ? "w" : "a")
    catch err
        err isa SystemError || rethrow()
        println(stderr, "Error: failed to open BackFlow dump file: ", path)
        return
    end
    try
        write_sample(io)
    finally
        close(io)
    end
end

bf_dump_value(io, x::Integer) = print(io, " ", x)
bf_dump_value(io, x::Real) = @printf(io, " %.17e", x)
bf_dump_value(io, x::Complex) = @printf(io, " %.17e %.17e", real(x), imag(x))

function bf_dump_line(io, name, row)
    print(io, name)
    for x in row
        bf_dump_value(io, x)
    end
    println(io)
end

# MakeSlaterElmBF includes empty spin-orbitals in its output. They have
# only a center term, even when the opposite spin is occupied.
function bf_complete_rows!(cache)
    b = cache.backflow
    num = cache.config.ele_num
    L = cache.data.modpara.nsite
    bf_prepare_rows!(b, num, L, length(gc_weights(cache)), cache.anti)
    # An SR Green probe needs the rows without writing cache.slater.
    # Leave those changes pending for the next materialization.
    b.update_rows && fill!(b.pending, true)
    for u in 1:2L
        if iszero(num[u]) && isempty(b.rows[u])
            push!(b.rows[u], (mod1(u, L), 1, 1))
            bf_group_row!(b, u)
        end
    end
    return nothing
end

function bf_complete_slater!(cache)
    b = cache.backflow
    L = cache.data.modpara.nsite
    bf_complete_rows!(cache)
    for q in eachindex(gc_weights(cache)), i in 0:(2L-2), j in (i+1):(2L-1)
        cache.anti && !(i < L <= j) && continue
        offset = (q-1)*(2L)^2
        value = cache.anti ? bf_pair(b, L, i, j, q) : bf_trial_entry(b, L, i, j, q, false)
        cache.slater[offset+i*2L+j+1] = value
        cache.slater[offset+j*2L+i+1] = cache.anti ?
            -bf_pair(b, L, i, j, q; down_first = true) : -value
    end
end

function bf_occupied_matrix!(a, slater, labels, stride, q)
    offset = (q-1)*stride^2
    for j in eachindex(labels), i in eachindex(labels)
        a[i, j] = -slater[offset + stride*labels[j] + labels[i]+1]
    end
    return a
end

function bf_dump_ip!(pf, cache, labels)
    n = length(labels)
    stride = length(cache.config.ele_num)
    a = view(cache.matrix, 1:n, 1:n)
    weights = gc_weights(cache)
    info = 0
    ip = zero(ComplexF64)
    pair = cache.backflow === nothing ? nothing : cache.backflow.pair
    if pair !== nothing && n == 2size(pair.f, 1)
        for q in eachindex(weights)
            pf[q], _ = bf_pair_factor!(pair, cache.slater, labels, stride÷2, q)
            ip += weights[q]*pf[q]
        end
        return info, ip
    end
    for q in eachindex(weights)
        bf_occupied_matrix!(a, cache.slater, labels, stride, q)
        status = _ordinary_zsktf2_c_order!(a, cache.pivots)
        if _full_skew_usable(status, a)
            pf[q] = utu2pfa(n, a, n, cache.pivots)
        else
            info = max(info, status)
            pf[q] = 0
        end
        ip += weights[q]*pf[q]
    end
    return info, ip
end

function bf_dump_max(a, b)
    value, idx, invalid = 0.0, -1, 0
    for k in eachindex(a, b)
        delta = abs(a[k]-b[k])
        if !isfinite(delta)
            invalid += 1
        elseif delta > value
            value, idx = delta, k-1
        end
    end
    return value, idx, invalid
end

function bf_identity_dump(io, audit, plain, dressed)
    dS, _, badS = bf_dump_max(audit.bare.slater, audit.dressed.slater)
    dP, _, badP = bf_dump_max(plain.pf, dressed.pf)
    println(io, "info_no_bf ", plain.info)
    println(io, "info_bf ", dressed.info)
    println(io, "nqp_full ", length(dressed.pf))
    println(io, "nsite2 ", length(audit.dressed.config.ele_num))
    bf_dump_line(io, "max_abs_slater_diff", dS)
    bf_dump_line(io, "max_abs_pf_diff", dP)
    println(io, "nan_count ", badS + badP)
end

function bf_dump_observables(cache, mask, basis, legacy, base)
    np = length(cache.config.ele_proj_cnt)
    nb = cache.backflow === nothing ? 0 : length(basis.params)
    no = length(basis.orbitals)
    first = 2np+3
    # The ordinary general-orbital gradient can also include a block
    # for variational translations after the orbital derivatives.
    nt = nb == 0 ? length(cache.data.opt_trans) : 0
    o = zeros(ComplexF64, 2*(1+np+nb+no+nt))
    work = similar(cache.matrix)
    vt = Vector{ComplexF64}(undef, length(cache.config.ele_num))
    energy = zero(ComplexF64)
    if base.info == 0 && isfinite(base.ip) && !iszero(base.ip)
        amp = gc_amplitude!(cache, mask)
        cache.anti && (energy = gc_local_energy(cache, mask, amp))
        if nb == 0
            gc_gradient!(o, cache, mask, amp[1], basis.index, basis.sign, basis.trans,
                         basis.phases, cache.data.qp_weights, work, vt)
        else
            bf_gradient!(o, cache, mask, amp[1], zeros(ComplexF64, nb+no), work, vt;
                         legacy_sr = legacy)
        end
    end
    return (; energy, proj = o[first:first+2nb-1], orbital = o[first+2nb:end-2nt])
end

function bf_difference_dump(io, sample, plain, dressed, a, b)
    value, idx, invalid = bf_dump_max(a.orbital, b.orbital)
    println(io, "sample ", sample)
    println(io, "info_no_bf ", plain.info)
    println(io, "info_bf ", dressed.info)
    println(io, "nslater ", length(a.orbital)÷2)
    bf_dump_line(io, "max_abs_slater_diff_o", value)
    println(io, "max_idx ", idx)
    # The Julia kernel computes both blocks in a single traversal. The
    # orbital derivative therefore uses the same order with either layout.
    bf_dump_line(io, "max_abs_main_order_slater_diff_o", value)
    println(io, "max_main_order_idx ", idx)
    println(io, "nan_count ", 2invalid)
    bf_dump_line(io, "e_no_bf", a.energy)
    bf_dump_line(io, "e_bf", b.energy)
    bf_dump_line(io, "abs_energy_diff", abs(b.energy-a.energy))
    if idx >= 0
        bf_dump_line(io, "no_bf_at_max", a.orbital[idx+1])
        bf_dump_line(io, "bf_at_max", b.orbital[idx+1])
    end
    println(io)
end

# Four directed spin channels in MakeProjBFCnt order, each with center,
# doublon-hole, opposite singles and mixed occupations. The last two
# groups exchange the roles of the site and neighbor.
function bf_dump_counts(b, num)
    L = length(b.neighbors)
    nr = length(first(b.neighbors))
    counts = zeros(Int, nr, L, 4, 4)
    for i in 1:L, (r, (k, _, _)) in enumerate(b.neighbors[i]), g in 0:3
        src, dst = g < 2 ? (i, k+1) : (k+1, i)
        spin = g%2
        channel = if src == dst
            1
        elseif iszero(num[src+spin*L])
            0
        else
            bf_channel(num, src, dst, 1, spin, L)
        end
        iszero(channel) || (counts[r, i, channel, g+1] = 1)
    end
    return vec(counts)
end

# The two directed contractions use opposite neighbor order. Include
# unoccupied centers too, using the completed rows from the Slater dump.
function bf_dump_coefficients(io, b, L, nq)
    np = length(b.params)
    a = zeros(ComplexF64, np+length(b.orbitals))
    z = similar(a)
    for q in 1:nq, i in 0:L-1, j in 0:L-1
        bf_pair(b, L, i, L+j, q, fill!(a, 0), one(ComplexF64))
        bf_pair(b, L, j, L+i, q, fill!(z, 0), one(ComplexF64); down_first=true)
        key = "_$(q-1)_$(i)_$j"
        bf_dump_line(io, "coef_orbital_a"*key, view(a, np+1:length(a)))
        bf_dump_line(io, "coef_orbital_b"*key, view(z, np+1:length(z)))
        for (tag, gradient) in (("a", a), ("b", z))
            bf_dump_line(io, "coef_proj_real_"*tag*key, view(gradient, 1:np))
            # The on-site coefficient is real even for complex parameters.
            bf_dump_line(io, "coef_proj_imag_"*tag*key,
                         (k == 1 ? zero(ComplexF64) : im*gradient[k] for k in 1:np))
        end
    end
end

function bf_fd_step()
    raw = get(ENV, "MVMC_BF_TEST_FD_STEP", "")
    isempty(raw) && return 1.0e-6
    step = tryparse(Float64, raw)
    step !== nothing && floatmin(Float64) <= step <= 0.01 && !occursin(r"\s\z", raw) ||
        error("invalid MVMC_BF_TEST_FD_STEP.")
    return step
end

function bf_dump_configuration(io, sample, cache, idx, base, energy)
    b, p = cache.backflow, cache.data.modpara
    L = p.nsite
    weights = cache.data.qp_weights
    counts = bf_dump_counts(b, cache.config.ele_num)
    nq = length(gc_weights(cache))
    metadata = (; sample, info_base = base.info, nprojbf = length(b.params),
        nslater = length(b.orbitals), nsite = L, nsite2 = 2L, nsize = length(idx),
        ne = p.nelec, nrange = length(first(b.neighbors)), nrangeidx = size(b.channels, 1),
        nqpfull = nq, nspgaussleg = p.nsp_gauss_leg, ap_flag = Int(p.nmp_trans < 0),
        nmptrans = abs(p.nmp_trans),
        negative_qptrans_sign_count = sum(q -> count(<(0), b.phases[q]), 1:nq),
        nonzero_theta_count = count(!iszero, counts), ip_base = base.ip,
        energy_base = energy, ele_idx = idx, ele_projbf_cnt = counts)
    for (key, row) in pairs(metadata)
        bf_dump_line(io, key, row)
    end
    for (k, x) in enumerate(b.params)
        bf_dump_line(io, "projbf_param_$(k-1)", x)
    end
    for (k, x) in enumerate(b.orbitals)
        bf_dump_line(io, "slater_param_$(k-1)", x)
    end
    for q in 1:nq
        bf_dump_line(io, "qp_transform_$(q-1)", b.trans[q])
        bf_dump_line(io, "qp_sign_$(q-1)", b.phases[q])
    end
    for i in 1:L
        shells = fill(-1, L)
        phases = zeros(Int, L)
        for (k, s, phase) in b.neighbors[i]
            shells[k+1] = s
            phases[k+1] = phase
        end
        bf_dump_line(io, "orbital_idx_$(i-1)", view(b.index, i, :))
        bf_dump_line(io, "orbital_sgn_$(i-1)", view(b.sign, i, :))
        bf_dump_line(io, "posbf_$(i-1)", first.(b.neighbors[i]))
        bf_dump_line(io, "rangeidx_$(i-1)", shells)
        bf_dump_line(io, "seam_phase_$(i-1)", phases)
    end
    for k in axes(b.channels, 1)
        bf_dump_line(io, "bfsubidx_$(k-1)", b.channels[k, :] .- 1)
    end
    haskey(ENV, "MVMC_BF_TEST_COEFFICIENT_DUMP") && bf_dump_coefficients(io, b, L, nq)
    bf_dump_line(io, "spgl_0",
        (weights.spgl_cos_sin[1], weights.spgl_cos_cos[1], weights.spgl_sin_sin[1]))
    for q in 1:nq
        bf_dump_line(io, "qp_weight_$(q-1)", gc_weights(cache)[q])
        for row in 0:(2L-1)
            start = (q-1)*(2L)^2 + row*2L
            bf_dump_line(io, "slater_elm_$(q-1)_$row", view(cache.slater, start+1:start+2L))
        end
    end
end

function bf_perturbed_ip!(pf, cache, labels, param, k, value)
    param[k] = value
    bf_slater!(cache, cache.config, length(labels), cache.data.modpara.nsite)
    return bf_dump_ip!(pf, cache, labels)
end

function bf_finite_differences!(cache, labels, base, param, analytic, h; projection)
    errors = zeros(2)
    indices = fill(-1, 2)
    max_diff = max_value = 0.0
    at_max = fd_at_max = zero(ComplexF64)
    index, imag_part = -1, 0
    invalid = failed = nonzero = 0
    pf = similar(base.pf)
    if base.info == 0 && isfinite(base.ip) && !iszero(base.ip)
        for k in eachindex(param), part in 1:2
            # Only the non-FSZ checker skips the fixed imaginary direction.
            cache.anti && projection && k == 1 && part == 2 && continue
            old = param[k]
            delta = part == 1 ? complex(h) : im*h
            (plus_info, plus), (minus_info, minus) = try
                (bf_perturbed_ip!(pf, cache, labels, param, k, old+delta),
                 bf_perturbed_ip!(pf, cache, labels, param, k, old-delta))
            finally
                param[k] = old
            end
            if plus_info != 0 || minus_info != 0 || !isfinite(plus) || !isfinite(minus)
                failed += 1
                continue
            end
            fd = _ordinary_complex_divide((plus-minus)/(2h), base.ip)
            value = analytic[2(k-1)+part]
            diff = abs(fd-value)
            if !isfinite(diff) || !isfinite(abs(fd))
                invalid += 1
                continue
            end
            nonzero += abs(fd) > 1e-12
            max_value = max(max_value, abs(fd))
            if diff > errors[part]
                errors[part], indices[part] = diff, k-1
            end
            if diff > max_diff
                max_diff, index, imag_part = diff, k-1, part-1
                at_max, fd_at_max = value, fd
            end
        end
    elseif projection
        failed += 1
    end
    return (; failed, invalid, nonzero, max_value, errors, indices, max_diff, index,
            imag_part, at_max, fd_at_max)
end

function bf_fd_extrema(io, proj, orb, bf_prefix)
    for (key, prefix, x) in (("projbf", bf_prefix, proj), ("orbital", "orbital_", orb))
        for (part, name) in enumerate(("real", "imag"))
            bf_dump_line(io, "max_abs_$(key)_fd_$name", x.errors[part])
            bf_dump_line(io, "max_$prefix$(name)_idx", x.indices[part])
        end
        bf_dump_line(io, "max_abs_$(key)_fd_diff", x.max_diff)
        bf_dump_line(io, "max_$(prefix)idx", x.index)
        bf_dump_line(io, "max_$(prefix)is_imag", x.imag_part)
    end
    for (prefix, x) in ((bf_prefix, proj), ("orbital_", orb))
        bf_dump_line(io, "$(prefix)analytic_at_max", x.at_max)
        bf_dump_line(io, "$(prefix)fd_at_max", x.fd_at_max)
    end
end

function bf_fd_dump(io, sample, cache, idx, labels, base, obs)
    h = bf_fd_step()
    basis = cache.backflow
    gc_config!(cache, base.mask)
    bf_complete_slater!(cache)
    bf_dump_configuration(io, sample, cache, idx, base, obs.energy)
    proj = bf_finite_differences!(cache, labels, base, basis.params, obs.proj, h; projection = true)
    orb = bf_finite_differences!(cache, labels, base, basis.orbitals, obs.orbital, h; projection = false)
    summary = (; step = h, fd_fail_count = proj.failed+orb.failed,
        nan_count = proj.invalid+orb.invalid, nonzero_fd_count = proj.nonzero,
        nonzero_orbital_fd_count = orb.nonzero, max_abs_fd_value = proj.max_value,
        max_abs_orbital_fd_value = orb.max_value)
    for (key, x) in pairs(summary)
        bf_dump_line(io, key, x)
    end
    bf_fd_extrema(io, proj, orb, "")
    for (name, values) in (("projbf", obs.proj), ("orbital", obs.orbital))
        for k in 1:2:length(values)
            bf_dump_line(io, "$(name)_derivative_$(k÷2)", view(values, k:k+1))
        end
    end
    println(io)
end

function bf_dump_base!(cache, mask, labels, full)
    cfg = gc_config!(cache, mask)
    if cache.backflow !== nothing
        if full
            bf_complete_slater!(cache)
        else
            bf_slater!(cache, cfg, length(labels), cache.data.modpara.nsite)
        end
    end
    pf = similar(gc_weights(cache))
    info, ip = bf_dump_ip!(pf, cache, labels)
    return (; mask, info, ip, pf)
end

function bf_dump_visit!(audit, mask, idx, spin, sample)
    sample >= audit.limit && return
    identity = sample == 0 && !isempty(audit.identity)
    component = sample == 0 && !isempty(audit.component)
    diff = !isempty(audit.diff)
    fd = !isempty(audit.fd)
    component || identity || diff || fd || audit.probe !== nothing || return
    d = audit.dressed
    labels = idx .+ spin .* d.data.modpara.nsite
    dressed = bf_dump_base!(d, mask, labels, identity || component)
    if component
        open(audit.component, "w") do io
            bf_component_dump!(io, d, labels, dressed, audit.ctx)
        end
    end
    if identity || diff
        plain = bf_dump_base!(audit.bare, mask, labels, false)
        if identity
            bf_write_dump(audit.identity, sample) do io
                bf_identity_dump(io, audit, plain, dressed)
            end
        end
    end
    if audit.probe !== nothing
        bf_green_dumps!(audit, sample, labels, dressed)
    end
    diff || fd || return
    b = bf_dump_observables(d, mask, d.backflow, audit.legacy, dressed)
    if diff
        a = bf_dump_observables(audit.bare, mask, d.backflow, false, plain)
        bf_write_dump(audit.diff, sample) do io
            bf_difference_dump(io, sample, plain, dressed, a, b)
        end
    end
    if fd
        bf_write_dump(audit.fd, sample) do io
            bf_fd_dump(io, sample, d, idx, labels, dressed, b)
        end
    end
end

struct BFFSZSRDump{A,B}
    path::String
    fixed::Bool
    bare::A
    dressed::B
end

function bf_fsz_measurement_dump(cache::GrandCanonicalCache{K}) where {K}
    p = cache.data.modpara
    path = get(ENV, "MVMC_BF_FSZ_SR_DIFF_DUMP", "")
    p.vmc_calc_mode == 1 && !isempty(path) || return nothing
    fixed = haskey(ENV, "MVMC_BF_FSZ_SR_DIFF_FIXED_CONFIG")
    if fixed && (p.nsite != 4 || p.nelec != 2 || length(first(cache.backflow.neighbors)) != 3)
        println(stderr, "Error: BF-FSZ SR fixed configuration requires Nsite=4, Nsize=4, and Nrange=3.")
        return nothing
    end
    return BFFSZSRDump(path, fixed, bf_dump_cache(K, cache.data; bare = true),
                       bf_dump_cache(K, cache.data))
end

function bf_dump_visit!(audit::BFFSZSRDump, caller, idx, spin, sample)
    sample == 0 || return
    cache = audit.dressed
    d = cache.data
    b = cache.backflow
    L = d.modpara.nsite
    h = 1.0e-6
    gc_config!(cache, caller)
    bf_complete_slater!(cache)
    initial = copy(cache.slater)
    # The configuration field always lists the optional four-site fixture.
    fixture = (0, 0, 1, 0, 1, 1, 3, 1)
    if audit.fixed
        labels = [fixture[k]+L*fixture[k+1] for k in 1:2:length(fixture)]
        mask = sum(x -> one(caller) << x, labels)
    else
        labels = idx .+ spin .* L
        mask = caller
    end
    plain = bf_dump_base!(audit.bare, mask, labels, false)
    base = bf_dump_base!(cache, mask, labels, false)
    a = bf_dump_observables(audit.bare, mask, b, false, plain)
    obs = bf_dump_observables(cache, mask, b, false, base)
    diff, index, invalid = if plain.info == 0 && !iszero(plain.ip) &&
                             base.info == 0 && !iszero(base.ip)
        bf_dump_max(a.orbital, obs.orbital)
    else
        (0.0, -1, 0)
    end
    cfg = gc_config!(cache, mask)
    counts = bf_dump_counts(b, cfg.ele_num)
    # FSZ counts the two forward spin channels only.
    theta = count(!iszero, view(counts, 1:length(counts)÷2))
    proj = bf_finite_differences!(cache, labels, base, b.params, obs.proj, h; projection = true)
    orb = bf_finite_differences!(cache, labels, base, b.orbitals, obs.orbital, h; projection = false)
    gc_config!(cache, caller)
    bf_complete_slater!(cache)
    restored, _, _ = bf_dump_max(cache.slater, initial)
    nt = abs(d.modpara.nmp_trans)
    nopt = max(1, d.n_qp_opt_trans)
    _, _, signs, _, opt = build_qp_trans_matrices(d)
    input_negative = sum(b.sign[i,j] < 0 for j in 2:2L for i in 1:j-1)
    fields = (; sample, fixed_configuration = Int(audit.fixed), configuration = fixture,
        info_no_bf = plain.info, info_bf = base.info, nprojbf = length(b.params),
        nslater = length(b.orbitals), ap_flag = Int(d.modpara.nmp_trans < 0),
        negative_qptrans_sign_count = sum(q -> count(<(0), signs[q]), 1:nt),
        negative_qpopttrans_sign_count = sum(q -> count(<(0), opt[q]), 1:nopt),
        negative_orbital_sign_count = count(<(0), b.sign),
        negative_orbital_input_sign_count = input_negative, nonzero_theta_count = theta,
        max_abs_caller_slater_restore_diff = restored, ip_bf = base.ip, step = h,
        fd_fail_count = proj.failed + orb.failed, nan_count = invalid + proj.invalid + orb.invalid,
        nonzero_projbf_fd_count = proj.nonzero, nonzero_orbital_fd_count = orb.nonzero,
        max_abs_identity_orbital_diff = diff, max_identity_orbital_idx = index)
    bf_write_dump(audit.path, sample) do io
        for (key, row) in pairs(fields)
            bf_dump_line(io, key, row)
        end
        bf_fd_extrema(io, proj, orb, "projbf_")
    end
end
