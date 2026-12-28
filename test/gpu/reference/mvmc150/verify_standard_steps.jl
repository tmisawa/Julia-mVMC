# Record the same sample indices as verify_steps.jl on upstream inputs.
# The C recording build only needs the saveEleConfig hook.
include("verify_steps.jl")
include("standard_inputs.jl")

full = length(ARGS) == 4 && last(ARGS) == "--full"
root, binaries, dry = standard_binaries(full ? ARGS[1:3] : ARGS)
@testset "C mVMC 1.5.0 Standard direct SR history for $model" for (model, _, _) in standard_cases
    mktempdir() do tmp
        dir = joinpath(tmp, "opt")
        steps = standard_input(dir, root, model, dry; steps=full ? nothing : 20)
        records = record_samples(dir, binaries...)
        verify_steps(dir, model, records; steps, samples=1000)
    end
end
