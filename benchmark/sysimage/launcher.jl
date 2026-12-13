# MPI launchers attach pipes to stdout and stderr. The singleton workload
# can see files or a terminal instead, leaving these methods to every rank.
precompile(Tuple{Type{Base.IOContext}, Base.PipeEndpoint, Pair{Symbol, Bool}})
precompile(Tuple{Type{Base.IOContext}, IOBuffer, Base.IOContext{Base.PipeEndpoint}})
precompile(Tuple{typeof(Base.displaysize), Base.IOContext{Base.PipeEndpoint}})
precompile(Tuple{typeof(Base.print), Base.IOContext{Base.PipeEndpoint}, String, String})
precompile(Tuple{typeof(Base.write), Base.IOContext{Base.PipeEndpoint}, Vector{UInt8}})
# Direct SR diagnostics (stochastic_opt.jl). Construct the format type on
# the build host as Printf's internal representation varies across Julia versions.
precompile(Tuple{typeof(Printf.format), IOStream, typeof(Printf.Format("%5d %5d %5d %5d % .5e % .5e % .5e %5d")), Int, Int, Int, Int, Float64, Float64, Float64, Int})
precompile(Tuple{typeof(Base.print), IOStream, String})
