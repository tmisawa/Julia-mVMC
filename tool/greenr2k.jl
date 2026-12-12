using MVMCOptimizers
length(ARGS) == 2 || error("Usage: julia --project=. tool/greenr2k.jl namelist.def geometry.dat")
greenr2k(ARGS...; verbose=true)
