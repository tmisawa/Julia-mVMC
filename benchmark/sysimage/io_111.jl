# PackageCompiler runs this script while emitting the Julia 1.11 image.
# In 1.11 the trace prints Printf's character parameters as raw code units
# (e.g. Char(0x65000000) for 'e'). Construct the types from Format instead.
import Printf

let
    # mpiexec connects bare pipes on Julia 1.11.
    precompile(println, (Base.PipeEndpoint, String))
    precompile(displaysize, (Base.PipeEndpoint,))
    precompile(write, (Base.PipeEndpoint, Vector{UInt8}))
    precompile(IOContext, (IOBuffer, Base.PipeEndpoint))

    # The singleton workload only reaches the root side of Reduce!.
    slice = typeof(view(ComplexF64[], 1:0))
    precompile(MPI.Reduce!, (MPI.RBuffer{slice, Nothing}, MPI.Op, Int, MPI.Comm))

    # Only the conversion letters and argument types affect specialization.
    # Cover parameters, energies, Green functions, SR statistics and counters.
    for pattern in ("eee", "eeee", "eeeeee", "ddddee", "ddddddddee", "ddddeeed", "fffddd")
        f = Printf.Format(join("%$c" for c in pattern))
        types = Tuple(c == 'd' ? Int : Float64 for c in pattern)
        precompile(Printf.format, (IOStream, typeof(f), types...))
        precompile(Printf.computelen,
                   (typeof(f.substringranges), typeof(f.formats), Tuple{types...}))
        rest = all(==(first(types)), types) ? first(types) : Any
        precompile(Tuple{typeof(Printf.format), Vector{UInt8}, Int,
                         typeof(f), first(types), Vararg{rest}})
        for (t, spec) in zip(types, f.formats)
            precompile(Printf.fmt, (Vector{UInt8}, Int, Tuple{types...}, Int, typeof(spec)))
            precompile(Printf.fmt, (Vector{UInt8}, Int, t, typeof(spec)))
            precompile(typeof(spec), fieldtypes(typeof(spec)))
        end
    end
end
