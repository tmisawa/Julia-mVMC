# C InitialSamplePlaceLocalSpinTry. Only redraw when the remaining itinerant
# sites cannot hold the electrons of one spin. A bounded final draw handles
# sectors whose probability under unrestricted sampling is very small.
function place_local_spins!(idx, cfg, spins, loc, ne, two_sz, rng; retries = 100)
    sites = length(loc)
    nlocal = count(==(1), loc)
    free = sites - nlocal
    up = ne + (spins === nothing || two_sz == -1 ? 0 : two_sz ÷ 2)
    down = 2ne - up
    low = max(0, nlocal-down, up-free)
    high = min(nlocal, up, sites-down)
    low <= high ||
        throw(ArgumentError("Electrons do not fit. Check Ncond, 2Sz and LocSpin"))
    if spins !== nothing
        for i = 1:2ne
            spins[i] = Int(i > up)
        end
    end
    for attempt = 0:retries
        fill!(idx, -1)
        fill!(cfg, -1)
        remaining = nlocal
        target = attempt==retries ? low + rng_mod(rng, high-low+1) : 0
        placed = 0
        for i in eachindex(loc)
            loc[i]==1 || continue
            if attempt==retries
                s = Int(rng_real2(rng)*remaining >= target)
                target -= s==0
                remaining -= 1
                offset = s*up
                size = s==0 ? up : down
                label = offset + rng_mod(rng, size)
                while idx[label+1]!=-1
                    label = offset + rng_mod(rng, size)
                end
            elseif spins===nothing
                s = label = 0
                while true
                    k = rng_mod(rng, ne)
                    s = Int(rng_real2(rng)>=0.5)
                    label = k+s*ne
                    idx[label+1]==-1 && break
                end
            else
                label = rng_mod(rng, 2ne)
                while idx[label+1]!=-1
                    label = rng_mod(rng, 2ne)
                end
                s = spins[label+1]
            end
            idx[label+1] = i-1
            cfg[i+s*sites] = spins===nothing ? label-s*ne : label
            placed += s==0
        end
        low<=placed<=high && return nothing
    end
    error("Local spin placement failed")
end
