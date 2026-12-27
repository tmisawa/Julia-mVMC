const SPIN_COMPONENTS = ("x", "y", "z", "xy", "yx", "xz", "yz", "zx", "zy")
const SpinProduct = NTuple{4,NTuple{2,Int}}

# Expand a spin-1/2 exchange tensor in raising, lowering and z operators.
# Each product with Sz below uses the up density minus the down density,
# so its coefficient includes the additional factor 1/2.
function spin_tensor(x, y, z, xy=0.0, yx=0.0, xz=0.0, yz=0.0, zx=0.0, zy=0.0)
    simple = abs(x - y) < 1e-6 && abs(xy) < 1e-6 && abs(yx) < 1e-6
    flip = complex(x + y, xy - yx) / 4
    pair = complex(x - y, -xy - yx) / 4
    return (; z, simple, flip, pair, plus_z=complex(xz, -yz) / 4, z_plus=complex(zx, -zy) / 4)
end

function spin_coupling!(options, key)
    if haskey(options, key)
        j = option!(options, key, 0.0)
        return spin_tensor(j, j, j)
    end
    return spin_tensor((option!(options, key * axis, 0.0) for axis in SPIN_COMPONENTS)...)
end

# Preserve the order of StdFace_GeneralJ, including the two opposite
# orientations of a bond that wraps onto itself in a small supercell.
function add_transverse!(exchange, terms, i, j, coupling)
    function add(s, t, u, v, value; reverse_sites=false)
        abs(value) < 1e-12 && return
        row = ((i,s), (i,t), (j,u), (j,v))
        partner = reverse_sites ? reverse(row) : ((i,t), (i,s), (j,v), (j,u))
        push!(terms, row => value, partner => conj(value))
    end
    add(0, 0, 0, 1, coupling.z_plus; reverse_sites=true)
    add(0, 1, 0, 0, coupling.plus_z; reverse_sites=true)
    if coupling.simple
        push!(exchange, (i, j) => -real(coupling.flip))
    else
        add(0, 1, 1, 0, coupling.flip)
        add(0, 1, 0, 1, coupling.pair)
    end
    add(0, 1, 1, 1, -coupling.plus_z; reverse_sites=true)
    add(1, 1, 0, 1, -coupling.z_plus; reverse_sites=true)
end

# Sign of a permutation of c†ₐ c_b c†_c c_d. A swap crossing a matching
# creation and annihilation index would introduce a contraction.
function permutation_sign(row, other)
    a, b, c, d = row
    a != d && b != c && (c,d,a,b) == other && return 1
    b != a && b != c && (c,b,a,d) == other && return -1
    c != b && c != d && (a,d,c,b) == other && return -1
    return 0
end

function merge_spin_products(terms)
    # Only products on the same unordered bond can coincide. Keep the
    # original output positions while limiting comparisons to each bond.
    bonds = Dict{Tuple{Int,Int},Vector{Int}}()
    rows, coefficients = first.(terms), last.(terms)
    for (k, row) in enumerate(rows)
        indices = get!(Vector{Int}, bonds, minmax(row[1][1], row[3][1]))
        push!(indices, k)
    end
    for indices in values(bonds)
        for k in eachindex(indices), l in k+1:length(indices)
            i, j = indices[k], indices[l]
            sign = rows[i] == rows[j] ? 1 : permutation_sign(rows[i], rows[j])
            sign == 0 && continue
            coefficients[i] += sign * coefficients[j]
            coefficients[j] = 0
        end
        # Print the Hermitian partner in reverse operator order.
        for k in eachindex(indices), l in k+1:length(indices)
            i, j = indices[k], indices[l]
            partner = reverse(rows[i])
            sign = permutation_sign(rows[j], partner)
            sign == 0 && continue
            rows[j] = partner
            coefficients[j] *= sign
        end
    end
    result = empty(terms)
    for ((a,b,c,d), value) in zip(rows, coefficients)
        # Repeated creation or annihilation without a contraction vanishes.
        (a == c || b == d) && a != b && a != d && c != b && c != d && continue
        isfinite(value) || throw(ArgumentError("Nonfinite InterAll coefficient"))
        abs(value) > 1e-6 && push!(result, (a,b,c,d) => value)
    end
    return result
end

function write_spin_products(emit, terms)
    isempty(terms) && return
    emit("InterAll", "interall.def") do io
        header(io, "NInterAll", length(terms), "========zInterAll====="; width=22)
        for ((a,b,c,d), value) in terms
            @printf(io, "%5d %5d %5d %5d %5d %5d %5d %5d %25.15f %25.15f\n",
                    a..., b..., c..., d..., real(value), imag(value))
        end
    end
end
