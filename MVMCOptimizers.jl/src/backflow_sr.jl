# In antiparallel BackFlow the measurement label order matters even when
# the sampler stores accepted amplitudes in sorted Fock order. Keep it for
# the factorization, the two derivative traversals and the Green probes.
struct BFPairSR
    pf::Vector{ComplexF64}
    inverse::Array{ComplexF64,3}
    trial::Vector{Int}
    positions::Vector{Int}
    counts::Vector{Int}
    forward::Array{Int,3}
    reverse::Array{Int,3}
    gradient::Vector{ComplexF64}
    partial::Vector{ComplexF64}
    selection::Union{Nothing,BFRowSelection}
    changed::Matrix{ComplexF64}
    candidate::Vector{ComplexF64}
end

function BFPairSR(cache, legacy)
    b = cache.backflow
    L = cache.data.modpara.nsite
    n = 2cache.data.modpara.nelec
    nq = length(gc_weights(cache))
    nr = legacy ? length(first(b.neighbors)) : 0
    rows = legacy ? BFRowSelection(L) : nothing
    gradient = zeros(ComplexF64, length(b.params)+length(b.orbitals))
    return BFPairSR(zeros(ComplexF64, nq), zeros(ComplexF64, n, n, nq), zeros(Int, n),
                    zeros(Int, 2L), similar(cache.config.ele_proj_cnt), zeros(Int, nr, L, 2),
                    zeros(Int, nr, L, 2), gradient, similar(gradient), rows,
                    zeros(ComplexF64, legacy ? L : 0, 2L), zeros(ComplexF64, nq))
end

# A canonical projection visits both spin directions. Coefficients for
# repeated occurrences of the same parameter are combined before contracting
# with the inverse. The second direction visits down-spin neighbors first.
function bf_projected_gradient!(work, cache, labels, ip)
    L = cache.data.modpara.nsite
    m = length(labels)÷2
    g = fill!(work.gradient, 0)
    for (q, weight) in enumerate(gc_weights(cache))
        factor = _ordinary_complex_divide(-0.5*weight*work.pf[q], ip)
        for down in (false, true), i in 1:m, j in 1:m
            a, b = down ? (j,i+m) : (i,j+m)
            v = factor*work.inverse[b,a,q]
            fill!(work.partial, 0)
            bf_pair(cache.backflow, L, labels[a], labels[b], q, work.partial,
                    one(ComplexF64); down_first=down)
            for k in eachindex(g)
                g[k] += v*work.partial[k]
            end
        end
    end
    return g
end

@inline function bf_sr_channel(num, i, j, shell, spin, L)
    iszero(num[i+spin*L]) && return -1
    channel = bf_channel(num, i, j, shell, spin, L)
    return channel == 0 ? -1 : channel == 1 ? 0 : mod1(channel-1, 3)
end

function bf_sr_neighbors!(work, basis, num, L)
    for s in 0:1, i in 1:L, (k, (j0, shell, _)) in enumerate(basis.neighbors[i])
        j = j0+1
        work.forward[k,i,s+1] = bf_sr_channel(num, i, j, shell, s, L)
        work.reverse[k,i,s+1] = bf_sr_channel(num, j, i, shell, s, L)
    end
    return nothing
end

@inline bf_sr_index(shell, channel) = channel == 0 ? 1 : 3shell+channel-2

@inline function bf_sr_orbital(basis, i, j)
    idx = basis.index[i,j]+1
    return idx == 0 ? zero(ComplexF64) : basis.sign[i,j]*basis.orbitals[idx]
end

# BackFlowDiff contracts in particle order. The two terms of each
# symmetric parameter must be added before multiplication by the inverse.
function bf_projection_trace!(g, work, basis, labels, L)
    m = length(labels)÷2
    channels = work.forward
    for a in 1:m, b in m+1:2m
        i, j = labels[a]+1, labels[b]+1-L
        v = work.inverse[b,a,1]
        if basis.active[i] || basis.active[j]
            g[1] -= 2v*bf_sr_orbital(basis, i, j)
        end
    end
    # BackFlowDiff accumulates the center term first. Its reverse
    # contribution reuses the forward bond slots and their shell numbers.
    # With differently ordered shells a reverse channel 3 can land on
    # shell zero, whose index 3*shell + channel - 2 is 1.
    for a in 1:m, b in m+1:2m
        i, j = labels[a]+1, labels[b]+1-L
        v = work.inverse[b,a,1]
        left, right = basis.neighbors[i], basis.neighbors[j]
        for mu in 0:3, nu in 0:3
            mu == nu == 0 && continue
            for k in eachindex(left)
                f = channels[k,i,1] == mu
                r = channels[k,j,2] == mu
                f || r || continue
                x, shell, phase = left[k]
                (shell == 0 ? mu in (0, 3) : mu != 0) || continue
                u = bf_sr_index(shell, mu)
                for l in eachindex(right)
                    forward = f && channels[l,j,2] == nu
                    reverse = r && channels[l,i,1] == nu
                    forward || reverse || continue
                    y, other, sign = right[l]
                    (other == 0 ? nu in (0, 3) : nu != 0) || continue
                    p = basis.channels[u,bf_sr_index(other,nu)]
                    value = zero(ComplexF64)
                    if forward
                        value -= phase*sign*bf_sr_orbital(basis, x+1, y+1)
                    end
                    if reverse
                        x2, _, p2 = left[l]
                        y2, _, s2 = right[k]
                        value -= p2*s2*bf_sr_orbital(basis, x2+1, y2+1)
                    end
                    g[p] -= v*value
                end
            end
        end
    end
    return nothing
end

# SlaterElmBFDiff visits the bare orbitals in site order. Follow each
# directed bond backwards to find the occupied centers it contributes to.
function bf_orbital_trace!(g, work, basis, L)
    pos = work.positions
    pf = only(work.pf)
    channels = work.reverse
    for i in 1:L, j in 1:L
        r = basis.index[i,j]+1
        iszero(r) && continue
        sign = basis.sign[i,j]
        a, b = pos[i], pos[L+j]
        if a > 0 && b > 0
            eta = basis.active[i] || basis.active[j] ? real(basis.params[1]) : 1.0
            g[r] -= eta*work.inverse[b,a,1]*pf*sign
        end
        left, right = basis.neighbors[i], basis.neighbors[j]
        for mu in 0:3, nu in 0:3
            mu == nu == 0 && continue
            for k in eachindex(left)
                channels[k,i,1] == mu || continue
                x, shell, phase = left[k]
                u = bf_sr_index(shell, mu)
                for l in eachindex(right)
                    channels[l,j,2] == nu || continue
                    y, other, phase2 = right[l]
                    p = basis.channels[u,bf_sr_index(other,nu)]
                    v = work.inverse[pos[L+y+1],pos[x+1],1]
                    g[r] -= -(sign*phase*phase2)*v*basis.params[p]*pf
                end
            end
        end
    end
    return nothing
end

function bf_legacy_gradient!(work, cache, labels, ip)
    L = cache.data.modpara.nsite
    basis = cache.backflow
    bf_sr_neighbors!(work, basis, cache.config.ele_num, L)
    g = fill!(work.gradient, 0)
    nb = length(basis.params)
    bf_projection_trace!(g, work, basis, labels, L)
    bf_orbital_trace!(view(g, nb+1:length(g)), work, basis, L)
    weight = only(gc_weights(cache))
    invip = _ordinary_complex_divide(one(ComplexF64), ip)
    for k in 1:nb
        g[k] = 0.5*weight*g[k]*only(work.pf)*invip
    end
    for k in nb+1:length(g)
        g[k] = weight*g[k]*invip
    end
    return g
end

function bf_legacy_hop!(work, cache, mask, next, dest, spin, complex)
    b, rows = cache.backflow, work.selection
    L = cache.data.modpara.nsite
    m = length(work.trial)÷2
    bf_complete_rows!(cache)
    bf_selected_rows!(rows, work.changed, b, mask, next, spin, cache.config.ele_num)
    # The real kernel stages row vectors and prefers the down row at an
    # intersection. The complex kernel first mirrors the changed up rows
    # into the lower triangle. These differ by roundoff on shared entries.
    for j in 1:m, i in 1:m
        up, down = work.trial[i]+1, work.trial[m+j]+1
        value = if !complex && (rows.selected[down] || down == dest)
            work.changed[up,down]
        elseif rows.selected[up] || (!complex && up == dest)
            work.changed[down-L,up]
        elseif rows.selected[down]
            work.changed[up,down]
        else
            rows.values[up,down]
        end
        b.pair.f[i,j] = value
    end
    return only(gc_weights(cache))*first(bf_pair_det!(b.pair))
end

function bf_projected_hop!(work, cache, index=-1)
    check = cache.backflow.green_check
    check === nothing || bf_green_failure(check, :energy, 1, index, 1)
    L = cache.data.modpara.nsite
    bf_slater!(cache, cache.config, length(work.trial), L)
    status, detail = bf_component_pf!(work.candidate, cache.slater, work.trial, 2L,
                                      cache.matrix, cache.pivots)
    iszero(status) || error("BackFlow transfer failed at component $detail")
    if check !== nothing && check.zero_first
        work.candidate[1] = 0
    end
    ip = zero(ComplexF64)
    for (q, weight) in enumerate(gc_weights(cache))
        ip += weight*work.candidate[q]
    end
    return ip
end

function bf_transfer_energy!(work, cache, visit, ip, complex)
    d = cache.data
    L = d.modpara.nsite
    mask = visit.mask
    energy = _lanczos_hamiltonian0(d, cache.config)
    legacy = work.selection !== nothing
    legacy && bf_selection_start!(cache, mask, work.selection)
    copyto!(work.trial, visit.orbitals)
    # The real identity path evaluates diagonal entries while preparing
    # each batch, then adds the hopping entries in their original order.
    batch = legacy && !complex
    terms = d.transfer_terms
    for (index, t) in enumerate(terms)
        if batch && (index-1)%8 == 0
            for k in index:min(index+7, length(terms))
                a = terms[k]
                if a.site1 == a.site2 && work.positions[a.site1+1+a.spin1*L] > 0
                    energy -= a.value
                end
            end
        end
        i, j = t.site1+t.spin1*L, t.site2+t.spin2*L
        m = work.positions[j+1]
        iszero(m) && continue
        if i == j
            batch || (energy -= t.value)
            continue
        end
        iszero(work.positions[i+1]) || continue
        next = xor(mask, (one(mask)<<i) | (one(mask)<<j))
        cfg = gc_config!(cache, next)
        make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, d)
        ratio = proj_ratio(cfg.ele_proj_cnt, work.counts, d)
        work.trial[m] = i
        candidate = legacy ? bf_legacy_hop!(work, cache, mask, next, i+1, t.spin1, complex) :
            bf_projected_hop!(work, cache, index-1)
        work.trial[m] = j
        green = complex ? conj(_ordinary_complex_divide(ratio*candidate, ip)) :
            ratio*real(candidate)/real(ip)
        energy -= t.value*green
    end
    return energy
end

function bf_sr_setup!(work, cache, visit)
    d = cache.data
    L = d.modpara.nsite
    labels = visit.orbitals
    cfg = gc_config!(cache, visit.mask)
    make_proj_cnt!(work.counts, cfg.ele_num, d)
    fill!(work.positions, 0)
    for (i, a) in enumerate(labels)
        work.positions[a+1] = i
    end
    bf_slater!(cache, cfg, length(labels), L)
    return nothing
end

function bf_sr_weight(d, counts, ip, stored)
    d.modpara.reweight == 1 || return 1.0
    logip = reference_log(reference_abs(ip)) + log_proj_val(counts, d)
    w = reference_exp(2*(logip-stored))
    isfinite(w) || error("Nonfinite BackFlow measurement weight")
    return w
end

function bf_set_sr_sample!(o, counts, g, legacy)
    fill!(o, 0)
    np = length(counts)
    set_projection_diff!(o, counts, np)
    for (k, val) in enumerate(g)
        o[2*(np+k)+1] = val
        if k != 1 || legacy
            o[2*(np+k)+2] = im*val
        end
    end
    return nothing
end

function bf_pair_measure!(cache, state, visit, work, complex)
    d = cache.data
    L = d.modpara.nsite
    labels = visit.orbitals
    bf_sr_setup!(work, cache, visit)
    ip = zero(ComplexF64)
    for (q, weight) in enumerate(gc_weights(cache))
        inv = view(work.inverse, :, :, q)
        pf, ok = bf_pair_factor!(cache.backflow.pair, cache.slater, labels, L, q, inv)
        # A zero component may still have a nonzero cofactor.
        ok && !iszero(pf) || return nothing
        work.pf[q] = pf
        ip += weight*pf
    end
    isfinite(ip) && !iszero(ip) || return nothing
    w = bf_sr_weight(d, work.counts, ip, visit.log_amplitude)
    legacy = work.selection !== nothing
    g = legacy ? bf_legacy_gradient!(work, cache, labels, ip) :
        bf_projected_gradient!(work, cache, labels, ip)
    bf_set_sr_sample!(state.sr_opt.sr_opt_o, work.counts, g, legacy)
    if isempty(d.pair_hop_terms) && isempty(d.exchange_terms) && isempty(d.inter_all_terms) &&
       isempty(d.nbody_inter_all) && isempty(d.anomalous_terms) &&
       all(t -> t.spin1 == t.spin2, d.transfer_terms)
        return bf_transfer_energy!(work, cache, visit, ip, complex), w
    end
    return gc_local_energy(cache, visit.mask, gc_amplitude!(cache, visit.mask)), w
end
