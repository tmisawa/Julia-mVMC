# Wannier90 matrices in StdFace use one record per line. Blank lines are
# skipped between records, but the first physical line is always a comment.
mutable struct WannierReader
    io::IO
    file::String
    line::Int
end

function wannier_error(r, message)
    throw(ArgumentError("$(r.file):$(r.line) $message"))
end

function wannier_record(r; comment=false, optional=false)
    while !eof(r.io)
        line = readline(r.io)
        r.line += 1
        occursin('\0', line) && wannier_error(r, "NUL byte in Wannier90 input")
        comment && return nothing
        fields = split(line)
        isempty(fields) || return fields
    end
    optional && return nothing
    wannier_error(r, "Unexpected end of Wannier90 input")
end

function wannier_integer(r, word)
    value = tryparse(Cint, word)
    isnothing(value) && wannier_error(r, "Invalid integer $word")
    return Int(value)
end

function wannier_number(r, word)
    value = tryparse(Float64, word)
    (isnothing(value) || !isfinite(value)) && wannier_error(r, "Invalid real number $word")
    return value
end

function wannier_dimension(r)
    fields = wannier_record(r)
    length(fields) == 1 || wannier_error(r, "Expected one dimension")
    n = wannier_integer(r, only(fields))
    n > 0 || wannier_error(r, "Expected a positive dimension")
    return n
end

function wannier_geometry(dir)
    file = joinpath(dir, "zvo_geom.dat")
    isfile(file) || throw(ArgumentError("Missing Wannier90 geometry $file"))
    return open(file) do io
        r = WannierReader(io, file, 0)
        function point()
            fields = wannier_record(r)
            length(fields) == 3 || wannier_error(r, "Expected three coordinates")
            return ntuple(i -> wannier_number(r, fields[i]), 3)
        end
        vectors = ntuple(_ -> point(), 3)
        n = wannier_dimension(r)
        n <= isqrt(typemax(Cint)) || wannier_error(r, "Too many orbitals")
        # A reduced basis may select just the first n centres of the file.
        centres = [point() for _ in 1:n]
        return (; dir, vectors, centres)
    end
end

function wannier_degeneracies(r, count)
    # StdFace validates the degeneracies but weights the periodic images
    # independently, using the spatial extent of the translation blocks.
    remaining = count
    while remaining > 0
        fields = wannier_record(r)
        remaining -= length(fields)
        remaining >= 0 || wannier_error(r, "Extra degeneracy values")
        for word in fields
            wannier_integer(r, word) > 0 || wannier_error(r, "Expected positive degeneracy")
        end
    end
end

function wannier_matrix(file, basis)
    return open(file) do io
        r = WannierReader(io, file, 0)
        wannier_record(r; comment=true)
        n, count = wannier_dimension(r), wannier_dimension(r)
        n >= basis || wannier_error(r, "Fewer orbitals than in zvo_geom.dat")
        # Check both the C index range and a lower bound on file size before
        # allocating storage from dimensions supplied by the input file.
        n^2 <= typemax(Cint) ÷ count || wannier_error(r, "Matrix dimensions are too large")
        n^2 * count <= filesize(io) ÷ 7 || wannier_error(r, "Incomplete Wannier90 matrix")
        wannier_degeneracies(r, count)
        blocks = Pair{Cell,Matrix{ComplexF64}}[]
        seen = Set{Cell}()
        pairs = falses(n, n)
        for block in 1:count
            values = Matrix{ComplexF64}(undef, basis, basis)
            fill!(pairs, false)
            shift = (0,0,0)
            for entry in 1:n^2
                fields = wannier_record(r)
                length(fields) == 7 || wannier_error(r, "Expected seven fields in a matrix entry")
                position = ntuple(i -> wannier_integer(r, fields[i]), 3)
                if entry == 1
                    shift = position
                    typemin(Cint) in shift && wannier_error(r, "Translation cannot be negated")
                    shift in seen && wannier_error(r, "Duplicate translation block $shift")
                    push!(seen, shift)
                elseif position != shift
                    wannier_error(r, "Inconsistent translation in block $block")
                end
                i, j = wannier_integer(r, fields[4]), wannier_integer(r, fields[5])
                (1 <= i <= n && 1 <= j <= n) || wannier_error(r, "Orbital index outside 1:$n")
                pairs[i,j] && wannier_error(r, "Duplicate orbital pair ($i, $j)")
                pairs[i,j] = true
                value = complex(wannier_number(r, fields[6]), wannier_number(r, fields[7]))
                # Validate all records, including those outside a reduced basis.
                i <= basis && j <= basis && (values[i,j] = value)
            end
            push!(blocks, shift => values)
        end
        isnothing(wannier_record(r; optional=true)) || wannier_error(r, "Extra matrix records")
        return blocks
    end
end
