using MPI, Statistics

const world = MPI.COMM_WORLD
const library = abspath(only(ARGS))

function direct!(v, iters, use_allreduce)
    ccall((:reduce_series, library), Cvoid, (Ptr{Cvoid}, Cint, Cint, Cint, Cint),
          v, length(v), iters, use_allreduce, eltype(v) == ComplexF64)
end

function wrapper!(v, iters, use_allreduce)
    for _ in 1:iters
        if use_allreduce
            MPI.Allreduce!(view(v, 1:length(v)), +, world)
        else
            MPI.Reduce!(view(v, 1:length(v)), +, world; root=0)
        end
    end
end

function measure(v, iters, use_allreduce)
    for f in (wrapper!, direct!)
        fill!(v, 1)
        f(v, 1, use_allreduce)
        if use_allreduce || MPI.Comm_rank(world) == 0
            @assert all(==(MPI.Comm_size(world)), v)
        end
        fill!(v, 0) # Avoid overflow during repeated in-place sums.
    end
    times = zeros(2, 11)
    for k in axes(times, 2), j in 1:2
        i = mod1(j + k, 2) # Alternate the order of the two implementations.
        MPI.Barrier(world)
        start = MPI.Wtime()
        if i == 1
            wrapper!(v, iters, use_allreduce)
        else
            direct!(v, iters, use_allreduce)
        end
        t = MPI.Wtime() - start
        times[i, k] = MPI.Allreduce(t, max, world) * 1e6 / iters
    end
    if MPI.Comm_rank(world) == 0
        println("ranks=", MPI.Comm_size(world), " n=", length(v), " allreduce=",
                use_allreduce, " us Julia / C ", vec(median(times, dims=2)))
    end
end

MPI.Init()
measure(zeros(ComplexF64, 5), 5000, true)
measure(zeros(ComplexF64, 256), 5000, false)
measure(zeros(ComplexF64, 768), 2000, false)
measure(zeros(773^2), 50, true)
MPI.Finalize()
