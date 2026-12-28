# Optional deterministic replay of Metropolis decisions observed in mVMC.
# See README.md for the two extra hooks in the recording executable.
using CUDA, MVMCOptimizers, Test
include("capture.jl")
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)

function decode_run(records, samples; empty_destinations)
    first(records)[1] == -1 || error("The recording executable needs the sampler hooks")
    initial = Int32.(first(records)[2:end])
    cfg = copy(initial)
    ne = length(cfg) ÷ 2
    packets = NTuple{5,UInt32}[]
    accepted = Int[]
    states = Vector{Int32}[]
    saved = 0
    for row in records[2:end]
        if row[1] >= 0
            # Check our label bookkeeping against every sample saved by C.
            @test cfg == row
            saved += 1
            continue
        end
        kind, label, spin, dest, word, accept = row
        @assert kind in (-2, -3) && spin in 0:1 && accept in 0:1
        exchange = kind == -3
        target = dest
        if empty_destinations
            # On Hubbard L128 every site is itinerant. The production
            # kernel selects by rank among empty sites of this spin.
            @assert !exchange
            sites = view(cfg, spin*ne+1:(spin+1)*ne)
            @assert dest ∉ sites
            target -= count(<(dest), sites)
        end
        push!(packets, (UInt32(label), UInt32(spin)<<31, UInt32(target),
                        exchange ? UInt32(0) : typemax(UInt32), UInt32(word)))
        if accept == 1
            i = 1 + spin*ne + label
            if exchange
                j = 1 + (1-spin)*ne + dest
                cfg[i], cfg[j] = cfg[j], cfg[i]
            else
                cfg[i] = dest
            end
        end
        push!(accepted, accept)
        push!(states, copy(cfg))
    end
    @test saved == samples
    @test 0 < sum(accepted) < length(accepted)
    tape = reshape(reinterpret(UInt32, packets), 5, 1, :)
    return (; initial, tape, accepted, states)
end

function replay(data, trace, mode)
    large = mode in (:immediate, :delayed)
    function start()
        state = gpu_state(data; configurations=reshape(trace.initial, :, 1))
        cache = mode === :refactor ? nothing :
                GPU.GPUSamplingCache(state; delayed=mode === :delayed)
        large && GPU.refresh_sampling_state!(state, cache)
        return (; state, cache)
    end
    opts = (; exchange_fraction=GPU.exchange_probability(data),
            empty_destinations=large, incremental_correlation=large, triangle_update=large)
    steps = length(trace.accepted)
    state, cache = start()
    for i in 1:steps
        tape = CuArray(trace.tape[:,:,i:i])
        gpu_sample!(state; steps=1, tape, cache, opts...)
        @test (i, only(Array(state.accepted))) == (i, trace.accepted[i])
        @test (i, vec(Array(state.configurations))) == (i, trace.states[i])
    end
    # Keep the entire history on device in a single kernel launch as well.
    state, cache = start()
    gpu_sample!(state; steps, tape=CuArray(trace.tape), cache, opts...)
    @test only(Array(state.accepted)) == sum(trace.accepted)
    @test vec(Array(state.configurations)) == last(trace.states)
end

function verify_sampler(dir, binaries; large=false, samples=large ? 300 : 32)
    initial = isfile(joinpath(dir, "initial.def")) ? ["initial.def"] : String[]
    records = record_samples(dir, binaries...; initial)
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
    trace = decode_run(records, samples; empty_destinations=large)
    @info "Metropolis tests" steps=length(trace.accepted) accepted=sum(trace.accepted)
    for mode in (large ? (:immediate, :delayed) : (:refactor, :cached))
        @testset "$mode" failfast=true begin
            replay(data, trace, mode)
        end
    end
    return records
end

if abspath(PROGRAM_FILE) == @__FILE__
    binaries = reference_binaries(ARGS)
    for model in models
        @testset "C mVMC 1.5.0 proposals on $model" failfast=true begin
            fixed_input(model, false) do dir
                verify_sampler(dir, binaries)
            end
        end
    end
    @testset "C mVMC 1.5.0 proposals on Hubbard L128" failfast=true begin
        mktempdir() do tmp
            dir = joinpath(tmp, "L128")
            large_optimization_input(dir, 1)
            verify_sampler(dir, binaries; large=true)
        end
    end
end
