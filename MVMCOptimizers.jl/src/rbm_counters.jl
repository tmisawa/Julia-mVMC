"""
    has_rbm_terms(data::ExpertModeData) -> Bool

Return true when any RBM section is present.
"""
function has_rbm_terms(data::ExpertModeData)::Bool
    # The C reader sets FlagRBM when it encounters the definition in the
    # namelist. A definition without mapping rows still activates its checks.
    return !isnothing(data.rbm_declared_widths) ||
           !isempty(data.charge_rbm_phys_layer_terms) ||
           !isempty(data.spin_rbm_phys_layer_terms) ||
           !isempty(data.general_rbm_phys_layer_terms) ||
           !isempty(data.charge_rbm_hidden_layer_terms) ||
           !isempty(data.spin_rbm_hidden_layer_terms) ||
           !isempty(data.general_rbm_hidden_layer_terms) ||
           !isempty(data.charge_rbm_phys_hidden_terms) ||
           !isempty(data.spin_rbm_phys_hidden_terms) ||
           !isempty(data.general_rbm_phys_hidden_terms)
end

@inline function _rbm_nneuron(
    modpara_n::Int,
    hidden_terms,
    phys_hidden_terms,
)::Int
    nh = isempty(hidden_terms) ? 0 : (maximum(t.site for t in hidden_terms) + 1)
    nph = isempty(phys_hidden_terms) ? 0 : (maximum(t.site2 for t in phys_hidden_terms) + 1)
    return max(max(modpara_n, nh), nph)
end

# Compile the three kinds of RBM mappings once per sampling pass. Parameter
# indices are one-based across all nine sections, with zero for an absent
# term. General RBMs use a separate visible unit for each spin orbital.
struct RBMLayer
    physical::Vector{Int}
    bias::Vector{ComplexF64}
    hidden::Vector{Int}
    weight::Matrix{ComplexF64}  # [neuron, site], contiguous for a hop
    link::Matrix{Int}
end

struct RBMPlan
    nsite::Int
    width::Int
    nparams::Int
    physical::Vector{ComplexF64}
    layers::NTuple{3,RBMLayer}
    block_size::Int
end

# The saved columns persist from the sampler to its measurement pass. A
# measurement can run parallel Green functions on the same read-only column.
mutable struct RBMSamples
    plan::RBMPlan
    saved::Matrix{ComplexF64}
    current::Vector{ComplexF64}
    occupation::Union{Nothing,Vector{Int}}
end

function rbm_layer(nsite, neurons, phys, hidden, links, params, widths, kind)
    n = _rbm_nneuron(neurons, hidden, links)
    nvisible = kind == 3 ? 2nsite : nsite
    physical = zeros(Int, nvisible)
    bias = zeros(ComplexF64, n)
    hidx = zeros(Int, n)
    # Some input files declare hidden biases without any couplings.
    weight = zeros(ComplexF64, n, isempty(links) ? 0 : nvisible)
    link = zeros(Int, size(weight))
    offset = sum(widths[1:kind-1]; init = 0)
    for term in phys
        r = term.site + 1 + (kind == 3 ? nsite * term.spin : 0)
        if 1 <= r <= nvisible && 0 <= term.idx < widths[kind]
            physical[r] = offset + term.idx + 1
            params[physical[r]] = term.value
        end
    end
    offset = sum(widths[1:kind+2])
    for term in hidden
        if 0 <= term.site < n && 0 <= term.idx < widths[kind+3]
            hidx[term.site+1] = offset + term.idx + 1
            bias[term.site+1] = term.value
        end
    end
    offset = sum(widths[1:kind+5])
    for term in links
        r = term.site1 + 1 + (kind == 3 ? nsite * term.spin : 0)
        h = term.site2 + 1
        if 1 <= r <= nvisible && 1 <= h <= n && 0 <= term.idx < widths[kind+6]
            link[h,r] = offset + term.idx + 1
            weight[h,r] = term.value
        end
    end
    return RBMLayer(physical, bias, hidx, weight, link)
end

function RBMPlan(data::ExpertModeData)
    widths = MVMCExpertModeParsers.rbm_section_sizes(data)
    physical = zeros(ComplexF64, sum(widths[1:3]))
    p = data.modpara
    n = p.nsite
    layers = (
        rbm_layer(n, p.nneuron_charge, data.charge_rbm_phys_layer_terms,
                  data.charge_rbm_hidden_layer_terms, data.charge_rbm_phys_hidden_terms,
                  physical, widths, 1),
        rbm_layer(n, p.nneuron_spin, data.spin_rbm_phys_layer_terms,
                  data.spin_rbm_hidden_layer_terms, data.spin_rbm_phys_hidden_terms,
                  physical, widths, 2),
        rbm_layer(n, p.nneuron_general, data.general_rbm_phys_layer_terms,
                  data.general_rbm_hidden_layer_terms, data.general_rbm_phys_hidden_terms,
                  physical, widths, 3),
    )
    width = length(physical) + sum(l -> length(l.hidden), layers)
    return RBMPlan(n, width, sum(widths), physical, layers, max(1, p.nblock_size_rbm_ratio))
end

# Rebuild the maps after every parameter update, including a burn-in restart.
function prepare_rbm_samples!(state, data, nsamples)
    if !has_rbm_terms(data)
        state.rbm = nothing
        return nothing
    end
    plan = RBMPlan(data)
    samples = state.rbm
    if samples === nothing || size(samples.saved) != (plan.width, nsamples)
        saved = zeros(ComplexF64, plan.width, nsamples)
        state.rbm = RBMSamples(plan, saved, zeros(ComplexF64, plan.width), nothing)
    else
        samples.plan = plan
        samples.occupation = nothing
    end
    return plan
end

@inline function rbm_visible(kind, num, r, n)
    kind == 1 && return num[r] + num[n+r] - 1
    kind == 2 && return num[r] - num[n+r]
    return 2num[r] - 1
end

"""
    make_rbm_cnt(ele_num, data_or_plan)

Evaluate MakeRBMCnt in site order, adding the bias once per neuron after
summing all its couplings. Mapping rows can appear in any input order.
"""
function make_rbm_cnt(num, data::ExpertModeData)
    has_rbm_terms(data) || return ComplexF64[]
    return make_rbm_cnt(num, RBMPlan(data))
end

function make_rbm_cnt(num, plan::RBMPlan)
    counts = zeros(ComplexF64, plan.width)
    offset = length(plan.physical)
    for (kind, layer) in enumerate(plan.layers)
        for r in eachindex(layer.physical)
            idx = layer.physical[r]
            idx == 0 && continue
            counts[idx] += rbm_visible(kind, num, r, plan.nsite)
        end
        for h in eachindex(layer.hidden)
            coupling = zero(ComplexF64)
            for r in axes(layer.weight, 2)
                coupling += layer.weight[h,r] * rbm_visible(kind, num, r, plan.nsite)
            end
            counts[offset+h] = layer.bias[h] + coupling
        end
        offset += length(layer.hidden)
    end
    return counts
end

"""
    update_rbm_cnt_hopping!(new, old, ri, rj, spin, data_or_plan)

Apply a spin-preserving hop from ri to rj. Subtract from the source
before adding to the destination, even when the two sites share a weight.
"""
function update_rbm_cnt_hopping!(new, old, ri, rj, spin, data::ExpertModeData)
    return update_rbm_cnt_hopping!(new, old, ri, rj, spin, RBMPlan(data))
end

function update_rbm_cnt_hopping!(new, old, ri, rj, spin, plan::RBMPlan)
    new === old || copyto!(new, old)
    ri == rj && return nothing
    offset = length(plan.physical)
    for (kind, layer) in enumerate(plan.layers)
        base = kind == 3 ? spin * plan.nsite + 1 : 1
        scale = kind == 1 ? 1 : kind == 2 ? 1 - 2spin : 2
        i, j = ri + base, rj + base
        a, b = layer.physical[i], layer.physical[j]
        a == 0 || (new[a] -= scale)
        b == 0 || (new[b] += scale)
        if !isempty(layer.weight)
            for h in eachindex(layer.hidden)
                new[offset+h] -= scale * layer.weight[h,i]
                new[offset+h] += scale * layer.weight[h,j]
            end
        end
        offset += length(layer.hidden)
    end
    return nothing
end

@inline function rbm_add_derivative!(out, idx, value)
    idx == 0 && return
    out[2idx-1] += value
    out[2idx] += im * value
end

"""
    set_rbm_diff!(out, counts, num, data_or_plan)

Fill the RBM part of the logarithmic derivatives in neuron-major order.
Different neurons and links may share an optimization parameter.
"""
function set_rbm_diff!(out, counts, num, data::ExpertModeData)
    return set_rbm_diff!(out, counts, num, RBMPlan(data))
end

function set_rbm_diff!(out, counts, num, plan::RBMPlan)
    n = 2 * plan.nparams
    if length(out) < n
        @warn "set_rbm_diff!: sr_opt_o too small for RBM derivatives (need $n, got $(length(out)))" maxlog=1
        return
    end
    fill!(@view(out[1:n]), 0)
    offset = length(plan.physical)
    for i in 1:min(length(counts), offset)
        rbm_add_derivative!(out, i, counts[i])
    end
    for (kind, layer) in enumerate(plan.layers)
        for h in eachindex(layer.hidden)
            offset + h > length(counts) && return
            t = rbm_tanh(counts[offset+h])
            rbm_add_derivative!(out, layer.hidden[h], t)
            for r in axes(layer.link, 2)
                xi = rbm_visible(kind, num, r, plan.nsite)
                rbm_add_derivative!(out, layer.link[h,r], xi * t)
            end
        end
        offset += length(layer.hidden)
    end
    return nothing
end
