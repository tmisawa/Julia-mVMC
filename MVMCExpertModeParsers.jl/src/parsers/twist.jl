# Lattice coordinates are indexed by site. The fourth coordinate is the
# orbital within the cell and does not enter the twist phase.
function read_lattice!(data, path)
    n = data.modpara.nsite
    n > 0 || error("Lattice requires Nsite > 0")
    lines = readlines(path)
    length(lines) == n + 5 || error("Lattice requires a five-line header and $n site rows")
    header = split(lines[2])
    length(header) == 5 || error("Expected name Nx Ny Nz Norb on line 2")
    dims = ntuple(j -> Int(parse(Cint, header[j+1])), 4)
    all(>(0), dims) || error("Lattice dimensions must be positive")
    sites = Vector{NTuple{4,Int}}(undef, n)
    seen = falses(n)
    for k in 6:length(lines)
        fields = split(lines[k])
        length(fields) == 5 || error("Expected site x y z orbital on line $k")
        i = parse(Int, fields[1])
        0 <= i < n || error("Invalid lattice site $i on line $k")
        seen[i+1] && error("Duplicate lattice site $i on line $k")
        coords = ntuple(j -> parse(Int, fields[j+1]), 4)
        all(j -> 0 <= coords[j] < dims[j], 1:4) ||
            error("Coordinates outside the lattice on line $k")
        sites[i+1] = coords
        seen[i+1] = true
    end
    data.lattice_dims = dims
    data.lattice_sites = sites
    return data
end

function read_twist!(data, path)
    n = data.modpara.nsite
    lines = readlines(path)
    length(lines) >= 5 || error("Twist requires a five-line header")
    header = split(lines[2])
    length(header) == 2 || error("Expected NTwist count on line 2")
    nt = Int(parse(Cint, header[2]))
    nt >= 0 || error("NTwist must be nonnegative")
    n > 0 && divrem(length(lines)-5, 2n) == (nt, 0) ||
        error("Expected 2*Nsite rows for each of $nt twists")
    nt == 0 && return data
    length(data.lattice_sites) == n || error("Twist requires Lattice")
    volume = prod(Int128, data.lattice_dims)
    if volume != n
        @warn "Lattice dimensions Nx*Ny*Nz*Norb = $volume differ from Nsite = $n. Using the dimensions as coordinate bounds."
    end

    # Precompute r⋅W, maintaining file order within each twist as in C.
    twists = Matrix{Tuple{Int,Float64}}(undef, 2n, nt)
    seen = falses(2n, nt)
    counts = zeros(Int, nt)
    for k in 6:length(lines)
        fields = split(lines[k])
        length(fields) == 6 || error("Expected twist site spin Wx Wy Wz on line $k")
        t, i, s = ntuple(j -> parse(Int, fields[j]), 3)
        0 <= t < nt && 0 <= i < n && s in 0:1 ||
            error("Invalid twist, site, or spin on line $k")
        slot = i + s*n + 1
        seen[slot,t+1] && error("Duplicate twist $t site $i spin $s on line $k")
        seen[slot,t+1] = true
        wx, wy, wz = ntuple(j -> parse(Float64, fields[j+3]), 3)
        x, y, z, _ = data.lattice_sites[i+1]
        phase = x*wx + y*wy + z*wz
        isfinite(phase) || error("Nonfinite twist phase on line $k")
        counts[t+1] += 1
        twists[counts[t+1],t+1] = (slot, phase)
    end
    data.twist = twists
    return data
end
