# C test-build controls for antiparallel BackFlow. Keep the sampler and its
# burn-in state independent of any configurations substituted at measurement.
struct BFMeasurementTest
    record::String
    labels::Matrix{Int}
    replay::Bool
    shift::Float64
    weights::String
    logs::Matrix{Float64}
    offset::Int
    rows::IOBuffer
end

function bf_read_labels!(labels, path, nsite, loc)
    invalid() = error("Error: invalid BackFlow measurement replay file.")
    n, samples = size(labels)
    n > 0 && iseven(n) && samples > 0 && samples <= typemax(Cint) ÷ n || invalid()
    try
        open(path) do io
            index = 0
            for line in eachline(io), token in eachsplit(line)
                index += 1
                ncodeunits(token) <= 127 && occursin(r"\A[+-]?[0-9]+\z", token) || invalid()
                x = tryparse(Cint, token; base=10)
                x === nothing && invalid()
                if index <= 2
                    x == (index == 1 ? samples : n) || invalid()
                else
                    index <= length(labels)+2 || invalid()
                    labels[index-2] = x
                end
            end
            index == length(labels)+2 || invalid()
        end
    catch err
        err isa SystemError || err isa Base.IOError || rethrow()
        invalid()
    end
    occupied = falses(2nsite)
    for i in axes(labels, 2)
        fail() = error("Error: invalid BackFlow replay configuration at sample $(i-1).")
        fill!(occupied, false)
        for k in axes(labels, 1)
            site = labels[k,i]
            0 <= site < nsite || fail()
            bit = site+1+(k > n÷2 ? nsite : 0)
            occupied[bit] && fail()
            occupied[bit] = true
        end
        for site in eachindex(loc)
            loc[site] == 1 && occupied[site] == occupied[site+nsite] && fail()
        end
    end
    return labels
end

function bf_measurement_test(cache, ctx)
    cache.backflow !== nothing && cache.anti || return nothing
    record = get(ENV, "MVMC_BF_TEST_RECORD_CONFIG", "")
    replay = get(ENV, "MVMC_BF_TEST_REPLAY_CONFIG", "")
    weights = get(ENV, "MVMC_BF_TEST_WEIGHT_DUMP", "")
    raw = get(ENV, "MVMC_BF_TEST_STORED_WEIGHT_SHIFT", "")
    all(isempty, (record, replay, weights, raw)) && return nothing
    d = cache.data
    p = d.modpara
    count = p.nvmc_sample
    test = collective_stage(ctx, "BackFlow measurement settings") do
        isempty(record) || isempty(replay) ||
            error("Error: invalid BackFlow replay: record and replay are exclusive.")
        shift = isempty(raw) ? 0.0 : tryparse(Float64, raw)
        shift !== nothing && isfinite(shift) && !occursin(r"\s\z", raw) ||
            error("MVMC_BF_TEST_STORED_WEIGHT_SHIFT must be a finite number.")
        save = !isempty(record) && ctx.rank0 == 0
        labels = save || !isempty(replay) ? Matrix{Int}(undef, 2p.nelec, count) : zeros(Int,0,0)
        if !isempty(replay) && ctx.rank0 == 0
            bf_read_labels!(labels, replay, p.nsite, get_loc_spn_array(d))
            println(stderr, "BackFlow measurement replay: samples=$count particles=$(2p.nelec)")
        end
        rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
        path = isempty(weights) ? "" : weights * @sprintf(".rank%04d", rank)
        ncodeunits(path) < 1024 || error("BackFlow weight dump path is too long on rank $rank.")
        logs = Matrix{Float64}(undef, 3, isempty(path) ? 0 : count)
        offset, _ = split_loop(count, ctx.rank1, ctx.size1)
        BFMeasurementTest(save ? record : "", labels, !isempty(replay), shift, path, logs,
                          offset, IOBuffer())
    end
    test.replay && bcast!(ctx, test.labels)
    return test
end

function bf_record_labels(test)
    isempty(test.record) && return
    open(test.record, "w") do io
        println(io, size(test.labels,2), " ", size(test.labels,1))
        for labels in eachcol(test.labels)
            join(io, labels, ' ')
            println(io)
        end
    end
end

bf_dump_weights(test) = test !== nothing && !isempty(test.weights)

function bf_test_visit!(test, cache, mask, idx, sample, logold)
    if test.replay
        idx = view(test.labels, :, sample)
        mask = zero(mask)
        nsite = cache.data.modpara.nsite
        for k in eachindex(idx)
            bit = idx[k] + (k > length(idx)÷2 ? nsite : 0)
            mask |= one(mask) << bit
        end
    elseif !isempty(test.record)
        copyto!(view(test.labels, :, sample), idx)
    end
    # The injection changes only the stored logarithm of the squared
    # amplitude, on even zero-based samples. Replay replaces it entirely.
    stored = 2logold + (isodd(sample) ? test.shift : 0.0)
    if test.replay || bf_dump_weights(test)
        psi, projection = gc_amplitude!(cache, mask)
        direct = reference_log(reference_abs(psi))
        if test.replay
            isfinite(direct) || error("nonfinite or zero BackFlow replay amplitude at sample $(sample-1).")
            stored = 2(direct + projection)
        end
        if bf_dump_weights(test)
            test.logs[1,sample] = stored
            test.logs[2,sample] = direct
            test.logs[3,sample] = projection
        end
    end
    return mask, idx, stored
end

function bf_weight_row!(test, local_index, w, energy)
    bf_dump_weights(test) || return
    i = test.offset + local_index
    @printf(test.rows, "%d %.17e %.17e %.17e %.17e %.17e\n",
            i-1, test.logs[1,i], test.logs[2,i], test.logs[3,i], w, real(energy))
end

function bf_write_weights!(test)
    bf_dump_weights(test) || return
    open(test.weights, "a") do io
        write(io, take!(test.rows))
    end
end
