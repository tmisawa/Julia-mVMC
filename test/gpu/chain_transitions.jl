using CUDA, MVMCOptimizers, MVMCExpertModeParsers, Test
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)
const CPU = MVMCOptimizers
const P = MVMCExpertModeParsers
const GPU = Base.get_extension(CPU, :MVMCCUDAExt)
include("cpu_oracle.jl")
include("reference/mvmc150/inputs.jl")

# Enumerate occupations independently of the proposal kernels. A local
# spin site must be singly occupied. Label the electrons in site order.
function chain_configurations(data)
    ns, ne = data.modpara.nsite, data.modpara.nelec
    local_sites = findall(==(1), CPU.get_loc_spn_array(data)) .- 1
    sites = [[i for i in 0:ns-1 if !iszero(mask & (1 << i))]
             for mask in 0:(1<<ns)-1 if count_ones(mask) == ne]
    return [vcat(a, b) for a in sites for b in sites
            if all(i -> (i in a) != (i in b), local_sites)]
end

# Probe both sides of a nontrivial Metropolis threshold. At the endpoints
# use the smallest and largest representable acceptance words.
function acceptance_words(p)
    (p == 0 || p == 1) && return (UInt32(0), typemax(UInt32))
    lower = floor(UInt32, max(0, p-1e-7) * 2.0^32)
    upper = floor(UInt32, min(typemax(UInt32), (p+1e-7) * 2.0^32))
    return lower, upper
end

function check_transitions(data, states)
    ns, ne = data.modpara.nsite, data.modpara.nelec
    ex = GPU.exchange_probability(data)
    oracle = cpu_state(data)
    amplitudes = [cpu_overlap(data, oracle, cfg) for cfg in states]
    weights = [abs2(x.ip) * exp(2 * real(x.logcorr)) for x in amplitudes]
    @test all(x -> isfinite(x) && x > 0, weights)
    lookup = Dict(cfg => i for (i, cfg) in enumerate(states))
    starts, ends = Int[], Int[]
    expected = Vector{Int}[]
    packets = NTuple{5,UInt32}[]
    moves = ex == 1 ? (true,) : ex == 0 ? (false,) : (false, true)
    for (k, cfg) in enumerate(states), exchange in moves, i in 1:2ne
        spin = Int(i > ne)
        for dest in 0:(exchange ? ne : ns)-1
            trial = copy(cfg)
            if exchange
                j = (1-spin)*ne + dest + 1
                trial[i], trial[j] = trial[j], trial[i]
            else
                trial[i] = dest
            end
            # Weight is invariant under relabeling within a spin sector.
            # An illegal move or a move onto the same site must be rejected.
            key = vcat(sort(trial[1:ne]), sort(trial[ne+1:end]))
            target = get(lookup, key, 0)
            p = target in (0, k) ? 0.0 : min(1.0, weights[target] / weights[k])
            for word in acceptance_words(p)
                accept = Float64(word) * 2.0^-32 < p
                push!(packets, (UInt32((i-1)%ne), UInt32(spin)<<31, UInt32(dest),
                                exchange ? UInt32(0) : typemax(UInt32), word))
                push!(starts, k)
                push!(ends, accept ? target : k)
                push!(expected, accept ? trial : cfg)
            end
        end
    end
    tape = CuArray(reshape(reinterpret(UInt32, packets), 5, length(starts), 1))
    state = gpu_state(data; configurations=stack(states[starts]))
    @test maximum(abs, Array(state.overlaps) - [x.ip for x in amplitudes[starts]]) < 1e-9
    gpu_sample!(state; steps=1, exchange_fraction=ex, tape)
    @test Array(state.accepted) == (starts .!= ends)
    @test Array(state.configurations) == stack(expected)
    ips = [abs(x.ip) for x in amplitudes[ends]]
    logs = [real(x.logcorr) for x in amplitudes[ends]]
    @test maximum(abs, abs.(Array(state.overlaps)) - ips) < 1e-9
    @test maximum(abs, Array(state.logcorrelations) - logs) < 1e-12
    return length(packets)
end

@testset "Metropolis transitions on $model" for (model, nstates, ndraws) in (
    ("hubbard_chain_real", 400, 28800),
    ("heisenberg_chain_real", 20, 720),
    ("kondo_chain_real", 346, 66432),
)
    fixed_input(model, false) do dir
        data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
        states = chain_configurations(data)
        @test length(states) == nstates
        @test check_transitions(data, states) == ndraws
    end
end
