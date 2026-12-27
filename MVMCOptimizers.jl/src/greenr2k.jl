module GreenR2K

using LinearAlgebra
using Printf

function unquote_field(value)
    first(value) in ('\'', '"') || return value
    q = string(first(value))
    return replace(chop(value; head=1, tail=1), q*q => q)
end

function settings(path)
    values = Dict{String,String}()
    open(path) do io
        while !eof(io)
            pos = position(io)
            line = strip(readline(io))
            isempty(line) && continue
            fields = split(line, r"[\s,]+"; limit=2)
            isempty(first(fields)) && continue
            key = lowercase(unquote_field(first(fields)))
            if key in ("onebodyg", "twobodyg", "modpara", "calcmod", "outputdir", "cdatafilehead")
                # File names can contain '/', which would terminate a list-directed read.
                length(fields) == 2 || error("Missing file name for $key")
                token = match(r"""^("(?:[^"]|"")*"|'(?:[^']|'')*'|[^'"\s]\S*)""", last(fields))
                isnothing(token) && error("Invalid quoted file name.")
                value = rstrip(unquote_field(token.match), ' ')
                ncodeunits(value) <= 256 || error("File name too long.")
                values[key] = value
            elseif key in ("nsite", "numave", "lanczos_max", "expecinterval", "exct",
                           "ndataidxstart", "ndataqtysmp", "calctype")
                seek(io, pos)
                # HPhi's NumAve and mVMC's NDataQtySmp set the same sample count.
                key == "ndataqtysmp" && (key = "numave")
                values[key] = read_fields(io, 2)[2]
            end
        end
    end
    return values
end

# A list-directed READ in greenr2k.F90 consumes just the requested
# fields, continuing on the next record when necessary. Discard the
# remainder of the last record, including any unused index metadata.
function read_fields(io, width)
    result = SubString{String}[]
    sizehint!(result, width)
    while length(result) < width
        eof(io) && error("Incomplete greenr2k input, expected $width fields")
        line = strip(readline(io))
        isempty(line) && continue
        if first(line) in ('\'', '"')
            label = match(r"""^(?:"(?:[^"]|"")*"|'(?:[^']|'')*')""", line)
            isnothing(label) && error("Invalid quoted greenr2k label")
            push!(result, label.match)
            length(result) == width && break
            line = chop(line; head=length(label.match), tail=0)
        end
        stop = findfirst(==('/'), line)
        if !isnothing(stop)
            line = SubString(line, firstindex(line), prevind(line, stop))
        end
        for field in eachsplit(line, c -> isspace(c) || c == ','; keepempty=false)
            if occursin('*', field) && occursin(r"^\d+\*", field)
                pair = split(field, '*'; limit=2)
                count = tryparse(Int, first(pair))
                !isnothing(count) && count > 0 && !isempty(last(pair)) ||
                    error("Invalid greenr2k repeat count")
                for _ in 1:min(count, width-length(result))
                    push!(result, last(pair))
                end
            else
                push!(result, field)
            end
            length(result) == width && break
        end
        !isnothing(stop) && length(result) < width &&
            error("Premature end of greenr2k input record")
    end
    return result
end

function real_field(field)
    if occursin('D', field) || occursin('d', field)
        field = replace(field, 'D'=>'e', 'd'=>'e')
    end
    value = tryparse(Float64, field)
    !isnothing(value) && return value
    # Fortran exponential editing can omit the exponent letter.
    m = match(r"^([+-]?(?:\d+\.?\d*|\.\d+))([+-]\d+)$", field)
    isnothing(m) && throw(ArgumentError("Invalid greenr2k real value $field"))
    return parse(Float64, m[1]*"e"*m[2])
end

function geometry(path, nsite)
    open(path) do io
        integers(n) = parse.(Int, read_fields(io, n))
        lattice = hcat((real_field.(read_fields(io, 3)) for _ in 1:3)...)
        twist = deg2rad.(real_field.(read_fields(io, 3)))
        box = hcat((integers(3) for _ in 1:3)...)
        points = NTuple{3,Int}[]
        sites = map(1:nsite) do _
            x, y, z, orbital = integers(4)
            orbital >= 0 || error("Negative orbital index")
            position = (x,y,z)
            r = findfirst(==(position), points)
            if isnothing(r)
                push!(points, position)
                r = length(points)
            end
            (r, orbital + 1)
        end
        nodes, steps = integers(2)
        nodes > 0 && (nodes == 1 || steps > 0) || error("Invalid reciprocal path")
        names = String[]
        pathpoints = Vector{Float64}[]
        for _ in 1:nodes
            fields = read_fields(io, 4)
            push!(names, unquote_field(fields[1]))
            push!(pathpoints, real_field.(fields[2:4]))
        end
        grid = integers(3)
        all(>=(0), grid) || error("Negative grid dimension")
        reciprocal = inv(transpose(lattice))
        k = [first(pathpoints)]
        distance = [0.0]
        labels = [0.0]
        for i in 2:nodes
            a, b = pathpoints[i-1], pathpoints[i]
            increment = norm(reciprocal * (b-a)) / steps
            for j in 1:steps
                t = j/steps
                push!(k, (1-t)*a + t*b)
                push!(distance, last(distance) + increment)
            end
            push!(labels, last(distance))
        end
        for x in 0:grid[1]-1, y in 0:grid[2]-1, z in 0:grid[3]-1
            push!(k, [x,y,z] ./ grid)
        end
        return (; lattice, twist, box, points, sites, names, grid, reciprocal, k, distance, labels)
    end
end

# Average over all equally short representatives, including ties on a cell face.
function kernels(g)
    charged = zeros(ComplexF64, length(g.k), length(g.points))
    neutral = similar(charged)
    origin = 0
    for (r, point) in enumerate(g.points)
        shortest = Inf
        images = Tuple{Vector{Int},Float64}[]
        for i in -2:2, j in -2:2, k in -2:2
            shift = [i,j,k]
            v = g.box * shift .+ point
            d = norm(g.lattice * v)
            if d < shortest - 1e-6
                empty!(images)
                shortest = d
            elseif abs(d-shortest) >= 1e-6
                continue
            end
            push!(images, (v, dot(shift, g.twist)))
        end
        iszero(first(images)[1]) && (origin = r)
        for (i, k) in enumerate(g.k)
            a = b = 0.0im
            for (v, phase) in images
                theta = -2π * dot(k, v)
                a += cis(theta + phase)
                b += cis(theta)
            end
            charged[i,r] = a / length(images)
            neutral[i,r] = b / (length(images)*length(g.points))
        end
    end
    origin > 0 || error("Geometry has no origin")
    return charged, neutral, origin
end

function indices(g, files, origin, mvmc)
    norb = maximum(last, g.sites)
    idx = zeros(Int, length(g.points), 8, norb, norb)
    counts = map(("onebodyg", "twobodyg")) do key
        name = key == "onebodyg" ? "OneBodyG" : "TwoBodyG"
        isfile(files[key]) || error("Cannot open the $name file")
        open(files[key]) do io
            read_fields(io, 1)
            count = parse(Int, read_fields(io, 2)[2])
            for _ in 1:3
                read_fields(io, 1)
            end
            for line in 1:count
                fields = parse.(Int, read_fields(io, key == "onebodyg" ? 4 : 8))
                i, s, j, t = fields[1:4]
                r, a = g.sites[i+1]
                r == origin || continue
                s in 0:1 && t in 0:1 || error("Invalid spin index")
                if key == "onebodyg"
                    q, b = g.sites[j+1]
                    s == t && (idx[q,1+s,a,b] = line)
                    continue
                end
                k, u, l, v = fields[5:8]
                q, b = g.sites[k+1]
                u in 0:1 && v in 0:1 || error("Invalid spin index")
                if i == j && k == l && s == t && u == v
                    idx[q,3+2s+u,a,b] = line
                end
                # mVMC stores transverse terms in exchange order. At i=k
                # one record supplies both a density and an exchange term.
                exchange = mvmc ? (i == l && j == k && s == t && u == v) :
                                  (i == j && k == l && s == v && t == u)
                exchange && s != u && (idx[q,7+s,a,b] = line)
            end
            return count
        end
    end
    any(iszero, @view idx[:,3:8,:,:]) && error("Missing indices for the Green function.")
    return idx, counts
end

function read_values(path, count, width)
    open(path) do io
        values = zeros(ComplexF64, count+1)
        for i in 1:count
            fields = read_fields(io, width+2)
            values[i+1] = complex(real_field(fields[width+1]), real_field(fields[width+2]))
        end
        return values
    end
end

function transform(prefix, suffix, idx, counts, origin, mvmc, charged, neutral)
    one = read_values(prefix * "_cisajs" * suffix, counts[1], 4)
    two = read_values(prefix * "_cisajscktalt" * suffix, counts[2], 8)
    nr, _, n, _ = size(idx)
    local_n(a,s) = one[1+idx[origin,s,a,a]]
    density(a) = local_n(a,1) + local_n(a,2)
    realspace = Matrix{ComplexF64}(undef, nr, 6)
    out = Array{ComplexF64}(undef, size(charged,1), 6, n, n)
    for b in 1:n, a in 1:n
        for r in 1:nr
            for s in 1:2
                realspace[r,s] = one[1+idx[r,s,a,b]]
            end
            uu, ud, du, dd, pm, mp = ntuple(s -> two[1+idx[r,2+s,a,b]], 6)
            if mvmc
                pm, mp = -pm, -mp
                if r == origin && a == b
                    pm += local_n(a,1)
                    mp += local_n(a,2)
                end
            end
            realspace[r,3] = uu + ud + du + dd - density(a)*density(b)
            realspace[r,4] = (uu - ud - du + dd)/4
            realspace[r,5] = pm
            realspace[r,6] = realspace[r,4] + (pm+mp)/2
        end
        @views mul!(out[:,1:2,a,b], charged, realspace[:,1:2])
        @views mul!(out[:,3:6,a,b], neutral, realspace[:,3:6])
    end
    return out
end

function write_grid(file, g, values)
    open(file, "w") do io
        println(io, join(g.grid, " "), "\n1\n", size(values,3))
        for v in eachcol(g.reciprocal)
            println(io, join(Float32.(v), " "))
        end
        mesh = length(g.distance)+1:size(values,1)
        for a in axes(values,3), k in mesh
            println(io, Float32(real(values[k,1,a,a])) + Float32(real(values[k,2,a,a])))
        end
        for a in axes(values,3), _ in mesh
            println(io, a)
        end
    end
end

function write_path(file, g, means, errors)
    open(file, "w") do io
        println(io, "# k-length[1]")
        col = 1
        for b in axes(means,4), a in axes(means,3)
            println(io, "# Orbital $b to Orbital $a")
            for label in ("UpUp", "DownDown", "Density", "SzSz", "S+S-", "S.S")
                print(io, "# ", label, "[", col+1, ",", col+2)
                isnothing(errors) || print(io, ",", col+13, ",", col+14)
                println(io, "]")
                col += 2
            end
            isnothing(errors) || (col += 12)
        end
        tables = isnothing(errors) ? (means,) : (means, errors)
        for (k, distance) in enumerate(g.distance)
            @printf(io, "%.14e", distance)
            for b in axes(means,4), a in axes(means,3), table in tables, s in 1:6
                value = table[k,s,a,b]
                @printf(io, " %.14e %.14e", real(value), imag(value))
            end
            println(io)
        end
    end
end

function batches(mode, params, dir)
    number(key) = parse(Int, params[key])
    if mode == 4
        start = number("ndataidxstart")
        count = number("numave")
        count > 0 && start >= 0 || error("Invalid mVMC data range")
        return [(".dat", (@sprintf("_%03d.dat", i) for i in start:start+count-1))]
    elseif mode == 0
        return [(".dat", (".dat",))]
    elseif mode == 1
        runs, steps, interval = number("numave"), number("lanczos_max"), number("expecinterval")
        min(runs, steps, interval) > 0 || error("Invalid TPQ data range")
        return (("_step$step.dat", ("_set$(i)step$step.dat" for i in 0:runs-1))
                for step in 0:interval:steps-1)
    elseif mode == 2
        line = readline(joinpath(dir, "CHECK_Memory.dat"))
        m = match(r"^\s*MAX\s+DIMENSION\s+idim_max\s*=\s*\+?([0-9]+)\s*$", line)
        count = isnothing(m) ? nothing : tryparse(Int32, m[1])
        (isnothing(count) || count <= 0) && error("Cannot read idim_max")
    elseif mode == 3
        count = number("exct")
        count > 0 || error("Invalid eigenstate count")
    else
        error("Unknown CalcType $mode")
    end
    return (("_eigen$i.dat", ("_eigen$i.dat",)) for i in 0:count-1)
end

"""
    greenr2k(namelist, geometry_file; output_dir=nothing, verbose=false)

Fourier transform mVMC or HPhi Green functions. Relative input paths resolve
against the namelist directory. The output directory contains both the input
Green tables and the resulting correlation and FermiSurfer files. A keyword
override takes precedence over OutputDir. Return the correlation file paths.
"""
function greenr2k(namelist, geometry_file; output_dir=nothing, verbose=false)
    root = dirname(abspath(namelist))
    files = settings(namelist)
    for key in ("onebodyg", "twobodyg", "modpara", "calcmod")
        haskey(files, key) || continue
        verbose && println("Read from ", files[key])
        files[key] = joinpath(root, files[key])
    end
    params = settings(files["modpara"])
    mode = haskey(files, "calcmod") ? parse(Int, settings(files["calcmod"])["calctype"]) : 4
    g = geometry(geometry_file, parse(Int, params["nsite"]))
    dir = isnothing(output_dir) ? joinpath(root, get(params,"outputdir","output")) : output_dir
    prefix = joinpath(dir, params["cdatafilehead"])
    groups = batches(mode, params, dir)
    if verbose && mode == 2
        println("Method : Full Diagonalization")
        println("Number of States : ", length(groups))
    end
    charged, neutral, origin = kernels(g)
    idx, counts = indices(g, files, origin, mode == 4)
    paths = String[]
    for (name, suffixes) in groups
        dims = (length(g.distance), 6, size(idx,3), size(idx,4))
        means = zeros(ComplexF64, dims)
        errors = zeros(ComplexF64, dims)
        n = 0
        for suffix in suffixes
            values = transform(prefix, suffix, idx, counts, origin, mode == 4, charged, neutral)
            write_grid(prefix * "_corr" * suffix * ".frmsf", g, values)
            # Online mean and separate real/imaginary standard errors.
            n += 1
            line = @view values[1:dims[1],:,:,:]
            for i in eachindex(means, line)
                delta = line[i] - means[i]
                means[i] += delta/n
                errors[i] += complex(real(delta)^2, imag(delta)^2)*((n-1)/n)
            end
        end
        if n > 1
            errors .= complex.(sqrt.(real.(errors)), sqrt.(imag.(errors))) ./ sqrt(n*(n-1))
        end
        path = prefix * "_corr" * name
        write_path(path, g, means, mode in (1,4) ? errors : nothing)
        push!(paths, path)
    end
    open(joinpath(root, "kpath.gp"), "w") do io
        labels = ["'$(replace(name, "'" => "''"))' $x" for (name, x) in zip(g.names, g.labels)]
        println(io, "set xtics (", join(labels, ", "), ")")
        println(io, "set ylabel 'Correlation function'\nset grid xtics lt 1 lc 0")
    end
    return paths
end

end # module
