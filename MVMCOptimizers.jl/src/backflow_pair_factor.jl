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

function bf_pair_factor!(b::BFPairFactor{T}, slater, labels, sites, q, inverse=nothing) where {T}
    m = size(b.f, 1)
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
            b.f[i,j] = -slater[offset + (2sites)*down + up+1]
        end
    end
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
    if inverse !== nothing
        size(inverse) == (2m, 2m) || throw(DimensionMismatch("BackFlow inverse"))
        bf_pair_inverse!(b) == 0 && all(isfinite, b.f) || return ComplexF64(pf), false
        # The Green kernel stores inv(-S) in Julia indexing. Mirror with a
        # transpose, without conjugating the generally complex entries.
        fill!(inverse, 0)
        for j in 1:m, i in 1:m
            inverse[m+i,j] = -b.f[i,j]
            inverse[j,m+i] = b.f[i,j]
        end
    end
    return ComplexF64(pf), true
end
