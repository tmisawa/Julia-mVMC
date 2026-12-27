# For antiparallel BackFlow the occupied skew matrix is [0 F; -Fᵀ 0].
# Keeping only the up/down block lets a single pivoted factorization
# supply both the Pfaffian and the two reciprocal blocks.
using LinearAlgebra: BlasInt, libblastrampoline
using LinearAlgebra.BLAS: @blasfunc

struct BFPairFactor{T}
    f::Matrix{T}
    pivots::Vector{BlasInt}
    work::Vector{T}
end

BFPairFactor(::Type{T}, m::Int) where {T} =
    BFPairFactor(Matrix{T}(undef, m, m), Vector{BlasInt}(undef, m), Vector{T}(undef, 64m))

# Keep pivots and LAPACK scratch in the cache. The hot proposal loop only
# requires GETRF. GETRI is called when the caller needs an inverse.
for (T, getrf, getri) in ((Float64, :dgetrf_, :dgetri_), (ComplexF64, :zgetrf_, :zgetri_))
    @eval function bf_pair_lu!(b::BFPairFactor{$T})
        n = size(b.f, 1)
        info = Ref{BlasInt}()
        ccall((@blasfunc($getrf), libblastrampoline), Cvoid,
              (Ref{BlasInt}, Ref{BlasInt}, Ptr{$T}, Ref{BlasInt}, Ptr{BlasInt}, Ref{BlasInt}),
              n, n, b.f, n, b.pivots, info)
        return info[]
    end
    @eval function bf_pair_inverse!(b::BFPairFactor{$T})
        n = size(b.f, 1)
        info = Ref{BlasInt}()
        ccall((@blasfunc($getri), libblastrampoline), Cvoid,
              (Ref{BlasInt}, Ptr{$T}, Ref{BlasInt}, Ptr{BlasInt},
               Ptr{$T}, Ref{BlasInt}, Ref{BlasInt}),
              n, b.f, n, b.pivots, b.work, length(b.work), info)
        return info[]
    end
end

function bf_pair_load!(f, slater, labels, sites, q)
    m = size(f, 1)
    m > 0 && length(labels) >= 2m && 1 <= q <= length(slater) ÷ (2sites)^2 ||
        throw(DimensionMismatch("BackFlow pairing block"))
    offset = (q-1)*(2sites)^2
    for j in 1:m
        down = labels[m+j]
        sites <= down < 2sites || throw(ArgumentError("Expected a down-spin label"))
        for i in 1:m
            up = labels[i]
            0 <= up < sites || throw(ArgumentError("Expected an up-spin label"))
            # The lower triangle of the row-major table is authoritative.
            f[i,j] = -slater[offset + (2sites)*down + up+1]
        end
    end
    return f
end

function bf_pair_det!(b::BFPairFactor{T}) where {T}
    m = size(b.f, 1)
    all(isfinite, b.f) || error("Nonfinite antiparallel BackFlow block")
    info = bf_pair_lu!(b)
    info < 0 && error("Invalid BackFlow GETRF argument $(-info)")
    info > 0 && return zero(ComplexF64), false
    pf = isodd(m ÷ 2) ? -one(T) : one(T)
    for i in 1:m
        b.pivots[i] == i || (pf = -pf)
        pf *= b.f[i,i]
    end
    isfinite(pf) || error("Nonfinite antiparallel BackFlow Pfaffian")
    return ComplexF64(pf), true
end

function bf_pair_solve!(b, inverse)
    m = size(b.f, 1)
    size(inverse) == (2m, 2m) || throw(DimensionMismatch("BackFlow inverse"))
    bf_pair_inverse!(b) == 0 && all(isfinite, b.f) || return false
    # The Green kernel stores inv(-S) in Julia indexing. Mirror with a
    # transpose, without conjugating the generally complex entries.
    fill!(inverse, 0)
    for j in 1:m, i in 1:m
        inverse[m+i,j] = -b.f[i,j]
        inverse[j,m+i] = b.f[i,j]
    end
    return true
end

function bf_pair_factor!(b, slater, labels, sites, q, inverse=nothing)
    bf_pair_load!(b.f, slater, labels, sites, q)
    pf, ok = bf_pair_det!(b)
    return pf, ok && (inverse === nothing || bf_pair_solve!(b, inverse))
end

# Only the single identity translation uses staged columns. Keep the two
# blocks separate until acceptance, including when a proposal is singular.
mutable struct BFPairTrial{T}
    reference::Matrix{T}
    proposal::Matrix{T}
    factor::BFPairFactor{T}
end

function BFPairTrial(T, m)
    block = BFPairFactor(T, m)
    return BFPairTrial(zeros(T, m, m), similar(block.f), block)
end

function bf_pair_trial!(pair, u, weight)
    m = size(pair.proposal, 1)
    for j in 1:m
        r = m+j
        d = u.positions[u.trial[r]+1]
        col = u.order[r]-m
        for i in 1:m
            a = u.positions[u.trial[i]+1]
            # Columns contain S[changed, other]. A changed down-spin
            # endpoint contributes the negative transpose of the pair.
            x = d != 0 ? -u.columns[i,d,1] :
                a != 0 ? u.columns[r,a,1] : pair.reference[i,j]
            pair.proposal[u.order[i],col] = x
        end
    end
    copyto!(pair.factor.f, pair.proposal)
    pf, ok = bf_pair_det!(pair.factor)
    ok && !iszero(pf) || return nothing
    u.candidate[1] = pf
    return weight*pf
end

function bf_pair_accept!(pair, u)
    bf_pair_solve!(pair.factor, view(u.inverse, :, :, 1)) || return false
    pair.reference, pair.proposal = pair.proposal, pair.reference
    return true
end
