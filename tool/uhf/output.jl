function pairing(model, state)
    n = model.n
    if only_ap(model.maps)
        # Pair the occupied up and down orbitals by ascending band index.
        _, up = diagonalize!(state.H[1:n,1:n], "up-spin orbital output")
        _, down = diagonalize!(state.H[n+1:end,n+1:end], "down-spin orbital output")
        bands = 1:model.occupied÷2
        return @views up[:,bands] * transpose(down[:,bands])
    end
    # With spin mixing, antisymmetrize each consecutive pair of bands.
    first = @view state.vectors[:,1:2:model.occupied]
    second = @view state.vectors[:,2:2:model.occupied]
    pair = first * transpose(second)
    return pair - transpose(pair)
end

only_ap(maps) = length(maps) == 1 && maps[1].kind == :AP

function write_map(model, map, pair, rng)
    kind = string(map.kind)
    params = zeros(ComplexF64, map.count)
    counts = zeros(Int, map.count)
    open(model.para * "_$(kind)_Fij.dat", "w") do io
        n = model.n
        for (i,j,param,sign) in map.entries
            value = only_ap(model.maps) ? pair[i,j-n] : pair[i,j]
            params[param] += sign * value
            counts[param] += 1
        end
        # The general dump includes even the unparametrized lower triangle.
        function emit(i, j)
            value = only_ap(model.maps) ? pair[i,j-n] : pair[i,j]
            out_j = map.kind == :AP ? j-n : j
            @printf(io, " %d %d %f %f\n", i-1, out_j-1, real(value), imag(value))
        end
        if map.kind == :General
            for s in 0:1, t in 0:1, i in 1:n, j in 1:n
                emit(i+s*n, j+t*n)
            end
        elseif map.kind == :P
            for i in 1:n, j in i+1:n
                emit(i, j)
                emit(i+n, j+n)
            end
        else
            for i in 1:n, j in 1:n
                emit(i, j+n)
            end
        end
    end
    all(>(0), counts) || error("Unused orbital parameter in $kind map")
    open(model.para * "_$(kind)Orbital_opt.dat", "w") do io
        key = map.kind == :General ? "NOrbitalIdx" : "NOrbital$kind"
        separator = repeat("=", 22)
        println(io, separator)
        println(io, key, "  ", map.count)
        for _ in 1:3
            println(io, separator)
        end
        for i in eachindex(params)
            value = params[i] / counts[i] + rand(rng)*model.noise
            @printf(io, "%d % .18e % .18e \n", i-1, real(value), imag(value))
        end
    end
end

function write_results(model, state, rng)
    (; data, n, occupied) = model
    open(data * "_result.dat", "w") do io
        @printf(io, " energy %.10f \n num    %.10f \n", state.energy, state.num)
    end
    open(data * "_eigen.dat", "w") do io
        for (i,value) in enumerate(state.vals)
            @printf(io, " %d  %.10f \n", i, value)
        end
    end
    open(data * "_gap.dat", "w") do io
        @printf(io, "  %.10f \n", state.vals[occupied+1] - state.vals[occupied])
    end
    open(data * "_UHF_cisajs.dat", "w") do io
        for i in 0:n-1, s in 0:1, j in 0:n-1, t in 0:1
            value = state.G[i+1+s*n,j+1+t*n]
            @printf(io, " %4d %4d %4d %4d %.10f %.10f\n", i, s, j, t, real(value), imag(value))
        end
    end
    if !isempty(model.maps)
        pair = pairing(model, state)
        for map in model.maps
            write_map(model, map, pair, rng)
        end
    end
end
