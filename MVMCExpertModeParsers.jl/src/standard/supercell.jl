# Standard mode represents the periodic box by its three lattice vectors.
# Work with integer numerators so that a point exactly on a boundary is
# assigned to the same cell for both orientations of the box.
const Cell = NTuple{3,Int}

struct Supercell
    vectors::NTuple{3,Cell}
    dual::NTuple{3,NTuple{3,Int128}}
    count::Int
end

function cofactor_rows(a, b, c)
    normal(u, v) = (u[2]*v[3] - u[3]*v[2], u[3]*v[1] - u[1]*v[3], u[1]*v[2] - u[2]*v[1])
    return (normal(b, c), normal(c, a), normal(a, b))
end

function Supercell(vectors)
    # Input components are C integers. Widen before computing the volume,
    # including when two large products nearly cancel.
    a, b, c = map(v -> Int128.(v), vectors)
    dual = cofactor_rows(a, b, c)
    volume = sum(a .* dual[1])
    iszero(volume) && throw(ArgumentError("Singular lattice vectors"))
    abs(volume) <= isqrt(typemax(Cint)) || throw(ArgumentError("Nsite² exceeds C index range"))
    volume < 0 && (dual = map(v -> .-v, dual))
    return Supercell(vectors, dual, Int(abs(volume)))
end

function fractional(box, point)
    return map(v -> sum(v .* point), box.dual)
end

# Convert the reduced fractional coordinates back to lattice coordinates.
# Each residue is smaller than the cell count, so this step fits in Int64.
function fold_cell(box, point)
    r = Int.(mod.(fractional(box, point), box.count))
    a, b, c = box.vectors
    return div.(r[1] .* a .+ r[2] .* b .+ r[3] .* c, box.count)
end

function boundary_wraps(grid, position)
    return fld.(fractional(grid.box, position), grid.box.count)
end

function boundary_sign(grid, position)
    return isodd(sum(boundary_wraps(grid, position) .* grid.anti)) ? -1 : 1
end

function hopping_phase(grid, position)
    return prod(grid.twists .^ boundary_wraps(grid, position))
end

grid_coordinates(grid, i) = grid.cells[i+1]
grid_index(grid, point) = grid.index[fold_cell(grid.box, point)]

const UNIT_CELL = ((1,0,0), (0,1,0), (0,0,1))

function read_box!(options, suffix, defaults; three_dimensional=false)
    take(key, default) = option!(options, key * suffix, default)
    # The full box uses Height, while the sublattice uses Hsub.
    height = isempty(suffix) ? "height" : "h"
    dimensions = three_dimensional ? ("w", "l", height) : ("w", "l")
    if any(key -> haskey(options, key * suffix), dimensions)
        w, l, h = take("W", 1), take("L", 1), three_dimensional ? take(height, 1) : 1
        min(w, l, h) > 0 || throw(ArgumentError("Lattice dimensions must be positive"))
        # Vector keywords left in options are rejected as conflicting inputs.
        return Supercell(((w,0,0), (0,l,0), (0,0,h)))
    end
    axes = ("W", "L", "H")
    vectors = ntuple(3) do i
        ntuple(3) do j
            component = defaults[i][j]
            if three_dimensional || (i <= 2 && j <= 2)
                take("a$(i-1)$(axes[j])", component)
            else
                component
            end
        end
    end
    return Supercell(vectors)
end

function lattice_cells(box)
    # Visit each cell once by walking the coordinate axes modulo the box.
    # Scanning its bounding rectangle could take arbitrarily many steps
    # for a narrow, skew box, even if the number of cells is small.
    cells = Cell[(0,0,0)]
    seen = Set(cells)
    i = 1
    while i <= length(cells)
        for step in UNIT_CELL
            point = fold_cell(box, cells[i] .+ step)
            point in seen && continue
            push!(seen, point)
            push!(cells, point)
        end
        i += 1
    end
    # StdFace counts W fastest, then L and finally height.
    return sort!(cells; by=reverse)
end

function cell_map(box, subbox)
    all(v -> fold_cell(subbox, v) == (0,0,0), box.vectors) ||
        throw(ArgumentError("Sublattice is incommensurate with the periodic box"))
    cells = lattice_cells(box)
    index = Dict(point => i-1 for (i, point) in enumerate(cells))

    # Orbitals are numbered when a translated cell pair first appears.
    # The first occurrence of a class can differ from the representative
    # used for momentum projection in a skew box.
    classes = Dict{Cell,Tuple{Int,Cell}}()
    origins = Tuple{Int,Cell}[]
    translations = Cell[]
    for point in cells
        reduced = fold_cell(subbox, point)
        push!(origins, get!(classes, reduced, (length(classes), point)))
        point == fold_cell(box, reduced) && push!(translations, point)
    end
    return (; box, cells, index, origins, translations)
end
