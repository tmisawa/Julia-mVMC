"""Complex unrestricted Hartree–Fock calculation for mVMC Expert inputs."""
module ComplexUHF

using LinearAlgebra
using Printf
using Random
using SFMT: SFMT19937RNG

include("uhf/input.jl")
include("uhf/solver.jl")
include("uhf/output.jl")

"""
    run_uhf(namelist; directory=pwd())

Resolve relative paths in `directory`, solve the unrestricted Hartree–Fock
equations, and write mVMC-compatible output there. Returns the energy, mixed
Green matrix, eigensystem, residual and convergence flag. An unconverged run
writes its last iterate. Invalid input and failed diagonalizations raise errors.
The SFMT generator uses process-global state, so run independent jobs in
separate processes.
"""
function run_uhf(namelist; directory=pwd())
    model = read_model(joinpath(directory, namelist), directory)
    rng = SFMT19937RNG()
    Random.seed!(rng, model.seed % UInt32)
    state = solve(model, rng)
    write_results(model, state, rng)
    return state
end

function main(args)
    # The upstream CLI accepts an unused second argument for legacy scripts.
    length(args) in 1:2 || error("Usage: julia --project=. tool/uhf.jl namelist.def [OptParaFile]")
    state = run_uhf(first(args))
    @printf("UHF step %d, energy %.12f, residual %.3e\n", state.step, state.energy, state.residual)
    state.converged || error("Hartree-Fock iteration limit reached. Last iterate written.")
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    try
        ComplexUHF.main(ARGS)
    catch err
        println(stderr, "Error: ", sprint(showerror, err))
        exit(1)
    end
end
