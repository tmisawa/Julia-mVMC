# BFRange stores directed bonds. A tuple is (neighbor, shell, seam phase)
# with zero-based sites, as in the other Expert tables.
function read_backflow(range_path, group_path, data)
    n = data.modpara.nsite
    ap = data.modpara.nmp_trans < 0
    lines = readlines(range_path)
    length(lines)>10 || error("Incomplete BFRange header")
    header = split(lines[2])
    length(header)==3 && header[1]=="Nrange" || error("Expected Nrange and NzBF")
    nr, z = parse.(Int, header[2:3])
    1<=nr<=n && z>0 && (nr-1)%z==0 || error("Invalid BFRange dimensions")
    length(lines)==10+n*nr || error("BFRange row count mismatch")
    nshell = (nr-1)÷z
    bonds = [NTuple{3,Int}[] for _ = 1:n]
    lookup = Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    width = length(split(lines[11]))
    width==4 || (!ap && width==3) || error("Invalid BFRange phase columns")
    for line in @view lines[11:end]
        row = parse.(Int, split(line))
        length(row)==width || error("Inconsistent BFRange fields")
        i, j, s = row
        phase = width==4 ? row[4] : 1
        0<=i<n && 0<=j<n && 0<=s<=nshell && (i==j)==(s==0) ||
            error("Invalid BFRange site or shell")
        phase==1 || (phase == -1 && ap && i!=j) || error("Invalid BFRange seam phase")
        haskey(lookup, (i, j)) && error("Duplicate BFRange bond")
        lookup[i, j]=(s, phase)
        push!(bonds[i+1], (j, s, phase))
    end
    all(v->length(v)==nr, bonds) || error("Each BFRange site must have Nrange neighbors")
    for i = 0:(n-1)
        haskey(lookup, (i, i)) || error("Missing BFRange center")
        for (j, s, phase) in bonds[i+1]
            last(get(lookup, (j, i), (0, 0)))==phase ||
                error("BFRange must be mutual with equal phases")
            for t = 1:min(length(data.qp_trans), abs(data.modpara.nmp_trans))
                u = data.qp_trans[t]
                signs = data.qp_trans_sgn[t]
                get(lookup, (u[i+1], u[j+1]), nothing)==(s, phase*signs[i+1]*signs[j+1]) ||
                    error("BFRange is inconsistent with TransSym")
            end
        end
    end
    m = 3nshell+1
    count = m*(m+1)÷2
    lines = readlines(group_path)
    length(lines)>10 && split(lines[2])==["NBackFlowIdx", "1"] ||
        error("Expected NBackFlowIdx 1")
    if split(lines[11])==["BFCompact", "1"]
        firstflag=12
    else
        firstflag = 11+(n*nr)^2
        length(lines)==firstflag-1+count || error("BF group count mismatch")
        seen = Set{NTuple{4,Int}}()
        for line in @view lines[11:(firstflag-1)]
            row = parse.(Int, split(line))
            length(row)==5 && row[5]==0 || error("BF requires group 0")
            i, j, k, l = row
            haskey(lookup, (i, k)) && haskey(lookup, (j, l)) ||
                error("BF neighbor outside BFRange")
            (i, j, k, l) in seen && error("Duplicate BF group row")
            push!(seen, (i, j, k, l))
        end
    end
    length(lines)==firstflag-1+count || error("BF optimization flag count mismatch")
    flags = fill(-1, count)
    for line in @view lines[firstflag:end]
        row = parse.(Int, split(line))
        length(row)==2 || error("Invalid BF flag row")
        i, v = row
        0<=i<count && flags[i+1]==-1 && v in (0, 1) || error("Invalid BF optimization flag")
        flags[i+1]=v
    end
    data.bf_neighbors = bonds
    data.bf_params = zeros(ComplexF64, count)
    data.bf_params[1]=1
    return flags
end

function apply_bf_flags!(data, flags)
    isempty(flags) && return
    offset = projection_layout(data).n_proj + count_rbm_parameters(data)
    ensure_optimization_flags_size!(data, 2count_variational_parameters(data))
    complex = any(!iszero, data.complex_flags) || any(t->t.is_complex, data.orbital_terms)
    for (i, flag) in enumerate(flags)
        data.optimization_flags[2*(offset+i)-1] = flag==1
        data.optimization_flags[2*(offset+i)] = flag==1 && complex && i>1
    end
end
