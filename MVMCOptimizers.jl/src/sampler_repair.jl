# Component repair for ordinary first-step measurements and shared drift logging.
# The counters for exceptional events are cumulative across measurement bins.
Base.@kwdef mutable struct SamplerRepair
    enabled::Bool
    logging::Bool
    stored::Vector{Float64}
    reference::Vector{Float64}
    floor::Vector{Float64} = similar(reference)
    current::Vector{Float64} = similar(reference)
    before::Vector{Float64} = similar(reference)
    proposed::Vector{Float64} = similar(reference)
    selected::BitVector = falses(length(reference))
    bin::Int = 0
    position::NTuple{3,Int} = (-1, -1, 0)
    accepts::Int = 0
    refreshes::Int = 0
    components::Int = 0
    total::Int = 0
    samples::Int = 0
    nonfinite::Int = 0
    max_drift::Float64 = 0.0
    drift_counts::Vector{Int} = zeros(Int, 3)
    events::Vector{Int} = zeros(Int, 14)
    event_counts::Dict{String,Int} = Dict{String,Int}()
    recovery::Vector{Int} = zeros(Int, 4)
    backflow::Bool = false
    lanczos_rejects::Vector{Int} = zeros(Int, 2)
    details::IOBuffer = IOBuffer()
end

function sampler_switch(name, ctx)
    value = get(ENV, name, "")
    code = value == "" ? -1 : value == "0" ? 0 : value == "1" ? 1 : 2
    code = bcast_scalar(ctx, code)
    code == 2 && throw(ArgumentError("$name accepts only 0 or 1"))
    return code
end

function sampler_repair(data, ctx; backflow = false)
    p = data.modpara
    supported =
        !backflow &&
        p.lanczos_mode == 1 &&
        p.lanczos_step == 1 &&
        p.lanczos_guide_eps == 0 &&
        p.nex_update_path == 1 &&
        p.nsplit_size == 1 &&
        data.i_flg_orbital_general == 0 &&
        !get_all_complex_flag(data) &&
        !has_rbm_terms(data)
    repair = sampler_switch("MVMC_SAMPLER_REPAIR", ctx)
    log = sampler_switch("MVMC_SAMPLER_DRIFT_LOG", ctx)
    bf_log = backflow && data.i_flg_orbital_general == 0 && p.nsplit_size == 1
    if log == 1 && !(supported || bf_log)
        throw(ArgumentError("Drift logging requires a supported measurement path"))
    end
    if !supported && repair == 1
        throw(
            ArgumentError(
                "Sampler repair requires real unguided first-step Lanczos with NExUpdatePath=1 and NSplitSize=1",
            ),
        )
    end
    enabled = supported && repair != 0
    logging = log < 0 ? enabled || (bf_log && p.lanczos_mode == 1) : log == 1
    enabled || logging || return nothing
    return SamplerRepair(;
        enabled,
        logging,
        backflow,
        stored = zeros(p.nvmc_sample),
        reference = zeros(backflow ? 0 : get_n_qp_full(data)),
    )
end

function reset_repair_bin!(r::SamplerRepair, bin)
    r.bin = bin
    r.position = (-1, -1, 0)
    r.accepts = r.refreshes = r.components = r.samples = r.nonfinite = 0
    r.max_drift = 0
    fill!(r.drift_counts, 0)
    fill!(r.recovery, 0)
    fill!(r.lanczos_rejects, 0)
    fill!(view(r.events, 1:12), 0)
end

function repair_event!(r, kind, q, mask, values, info, action)
    r.logging || return
    count = get(r.event_counts, kind, 0)
    if count >= 4
        r.events[14] += 1
        return
    end
    r.events[13] += 1
    r.event_counts[kind] = count+1
    print(r.details, "E ", r.bin, " ", join(r.position, " "), " ", kind, " ", q, " ", mask)
    for x in values
        @printf(r.details, " %.17e", x)
    end
    println(r.details, " ", info, " ", action)
end

function scaled_pfaffians!(dst, pf)
    peak = 0.0
    for x in pf
        abs(x)>peak && (peak=abs(x))
    end
    for q in eachindex(dst)
        dst[q] = isfinite(peak) && peak > 0 && isfinite(pf[q]) ? abs(pf[q])/peak : 0.0
    end
end

function reset_repair_reference!(r, pf, current, info)
    r.enabled || return
    if info != 0 || !isfinite(current)
        r.recovery[4] += 1
        repair_event!(
            r,
            "current",
            -1,
            0,
            (current, current, NaN, NaN, NaN, NaN),
            info,
            "abort-rebuild",
        )
        error("Failed to establish a finite sampler amplitude")
    end
    scaled_pfaffians!(r.reference, pf)
    copyto!(r.floor, r.reference)
end

function log_accept(old, proposed, projection, draw)
    isfinite(old) && isfinite(proposed) && isfinite(projection) || return false
    diff = projection + (proposed-old)
    return !isnan(diff) && (diff>=0 || draw==0 || 0.5log(draw)<diff)
end

function repair_proposal!(r, old, new, x, draw, pf, proposal, outstep, instep, move)
    r.position = (outstep, instep, move)
    ratio = exp(2*(x+(new-old)))
    accept = r.enabled ? log_accept(old, new, x, draw) : isfinite(ratio) && ratio>draw
    if r.logging
        r.events[1] += new == -Inf
        r.events[2] += ratio == 0 && isfinite(old) && isfinite(new) && isfinite(x)
        r.events[3] += !isfinite(ratio)
        if new == -Inf || ratio == 0 || !isfinite(ratio)
            repair_event!(
                r,
                "proposal",
                -1,
                0,
                (old, new, x, ratio, 0, 0),
                0,
                accept ? "accept-log" : "reject",
            )
        end
    end
    if r.enabled && accept
        copyto!(r.before, pf)
        copyto!(r.proposed, proposal)
    end
    return accept
end

function repair_components!(r, idx, data, state)
    pf = state.slater_matrix.pf_m_real
    scaled_pfaffians!(r.current, pf)
    finite = all(isfinite, r.before) && all(isfinite, r.proposed)
    oldpeak = maximum(abs, r.before)
    newpeak = maximum(abs, r.proposed)
    for q in eachindex(pf)
        old = oldpeak > 0 ? abs(r.before[q])/oldpeak : 0.0
        proposed = newpeak > 0 ? abs(r.proposed[q])/newpeak : 0.0
        finite && (r.floor[q] = min(old, r.floor[q]))
        grown = r.reference[q] <= 0 || r.current[q] > 1000r.reference[q]
        jump = finite && proposed > 1000old
        from_min = finite && proposed > 1000r.floor[q]
        mask = grown + 2jump + 4from_min
        r.selected[q] = mask != 0
        mask == 0 && continue
        before = pf[q]
        info = calculate_m_all_real!(idx, q, q+1, data, state)
        r.events[5] += before == 0
        r.events[6] += info == 0 && pf[q] == 0
        r.events[8] += info != 0
        if before == 0 ||
           r.before[q] == 0 ||
           pf[q] == 0 ||
           !isfinite(before) ||
           !isfinite(pf[q]) ||
           info != 0
            repair_event!(
                r,
                "component",
                q-1,
                mask,
                (r.before[q], r.proposed[q], before, pf[q], r.reference[q], r.floor[q]),
                info,
                info == 0 ? "refresh" : "abort",
            )
        end
        info == 0 || error("Sampler component factorization failed for projection $(q-1)")
        r.components += 1
        r.total += 1
        r.reference[q] = r.current[q]
    end
    changed = any(r.selected)
    if changed
        r.refreshes += 1
        scaled_pfaffians!(r.current, pf)
    end
    for q in eachindex(pf)
        r.floor[q] = r.selected[q] ? r.current[q] : min(r.floor[q], r.current[q])
    end
    return changed
end

# An accepted move is provisional until the projected amplitude is finite.
# Directly evaluated zero weight permits rollback. Factorization failure does not.
function repair_accepted!(r, new, old, mi, mj, ri, rj, s, data, state)
    ec = state.electron_config
    idx = ec.tmp_ele_idx
    pf = state.slater_matrix.pf_m_real
    stop = length(pf)+1
    if r.enabled && repair_components!(r, idx, data, state)
        new = log(abs(calculate_ip_real(pf, 1, stop, data; reduce = :none)))
    end
    rebuilt = r.enabled && !isfinite(new)
    if rebuilt
        r.events[4] += 1
        r.recovery[1] += 1
        info = calculate_m_all_real!(idx, 1, stop, data, state)
        current =
            info == 0 ? log(abs(calculate_ip_real(pf, 1, stop, data; reduce = :none))) : NaN
        if current == -Inf
            repair_event!(
                r,
                "current",
                -1,
                0,
                (new, current, NaN, NaN, NaN, NaN),
                0,
                "rollback-zero",
            )
            p = data.modpara
            args = (idx, ec.tmp_ele_cfg, ec.tmp_ele_num, p.nsite, p.nelec)
            mj >= 0 && revert_ele_config!(mj, rj, ri, 1-s, args...)
            revert_ele_config!(mi, ri, rj, s, args...)
            r.recovery[1] += 1
            info = calculate_m_all_real!(idx, 1, stop, data, state)
            restored = log(abs(calculate_ip_real(pf, 1, stop, data; reduce = :none)))
            reset_repair_reference!(r, pf, restored, info)
            r.recovery[3] += 1
            repair_event!(
                r,
                "current",
                -1,
                0,
                (old, restored, NaN, NaN, NaN, NaN),
                0,
                "restored-old-reject",
            )
            return false, restored, true
        end
        reset_repair_reference!(r, pf, current, info)
        r.recovery[2] += 1
        repair_event!(
            r,
            "current",
            -1,
            0,
            (new, current, NaN, NaN, NaN, NaN),
            0,
            "recovered-accepted",
        )
        new = current
    end
    r.accepts += 1
    return true, new, rebuilt
end

function measurement_weight!(r::SamplerRepair, sample, ip, counts, data, state)
    r.logging || return 1.0
    record_drift!(r, log(abs(ip)), log_proj_val(counts, data), r.stored[sample+1])
    return 1.0
end

function record_drift!(r, logip, proj, stored)
    r.samples += 1
    drift = abs(2*(logip+proj)-stored)
    r.events[7] += logip == -Inf
    if isfinite(drift)
        r.max_drift = max(r.max_drift, drift)
        for (k, tol) in enumerate((1e-6, 1e-3, 1.0))
            r.drift_counts[k] += drift > tol
        end
    else
        r.nonfinite += 1
    end
    return nothing
end

function record_repair_measurement!(r, sample, ip, counts, data, energy, outcome)
    r.logging || return
    outcome == 2 && (r.events[11] += 1)
    stored = r.stored[sample+1]
    logip = log(abs(ip))
    if outcome != 0 || !isfinite(logip) || !isfinite(stored)
        r.position = (-1, -1, 0)
        repair_event!(
            r,
            "measure",
            -1,
            0,
            (logip, log_proj_val(counts, data), stored, 1.0, real(energy), sample),
            outcome,
            outcome == 2 ? "skip-energy" : "accumulate",
        )
    end
end

function finish_lanczos_sampling!(
    r::SamplerRepair,
    data,
    ctx,
    ismp,
    output_dir;
    failed = false,
)
    r.logging || return
    # MultiDef numbers files by world rank, including one-rank groups.
    rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    path = _output_path(@sprintf("sampler_drift_r%04d.dat", rank), output_dir)
    open(path, ismp==0 ? "w" : "a") do io
        if ismp == 0
            println(
                io,
                "# Z bin proposalZero ratioUnderflow ratioNonfinite currentNonfinite componentZeroPre componentZeroPost measurementZero repairFailed measureWeightZero skipWeight skipEnergy measureFactorFailed detailsTotal suppressedTotal",
            )
            println(
                io,
                "# E bin out in move kind qp mask a b c d e f info action; max 4 per kind/rank/run",
            )
            println(io, "# R bin fullRebuild recovered rollback failed")
            println(
                io,
                "# Q bin samples nonfinite maxAbsDrift gt1e6 gt1e3 gt1 accepts refreshAccepts components",
            )
            r.backflow && println(io, "# B bin lanczosRejectRebuild lanczosRejectNonfinite")
        end
        write(io, take!(r.details))
        @printf(io, "Q %d %d %d %.17e ", ismp, r.samples, r.nonfinite, r.max_drift)
        println(
            io,
            join(r.drift_counts, " "),
            " ",
            r.accepts,
            " ",
            r.refreshes,
            " ",
            r.components,
        )
        println(io, "Z ", ismp, " ", join(r.events, " "))
        println(io, "R ", ismp, " ", join(r.recovery, " "))
        r.backflow && println(io, "B ", ismp, " ", join(r.lanczos_rejects, " "))
        !failed &&
            ismp+1 == data.modpara.n_data_qty_smp &&
            println(io, "F refreshTotal ", r.total)
    end
end
