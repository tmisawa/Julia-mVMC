"""
    run_mvmc_150(input; opt_para=nothing, standard=false, binary_output=false, executable=...)

Run the external C mVMC 1.5.0 solver for the full upstream feature set.
Set `MVMC_150_BIN` or pass the path to `vmc.out` as `executable`. Paths to
the input and optional initial parameters are relative to the caller.
The child runs in the input directory, so relative definitions and OutputDir
resolve there. Standard mode generates definitions in that directory.
Returns the working directory on success. A nonzero exit raises ProcessFailedException.
"""
function run_mvmc_150(
    input::AbstractString;
    opt_para::Union{Nothing,AbstractString} = nothing,
    standard::Bool = false,
    binary_output::Bool = false,
    executable::AbstractString = get(ENV, "MVMC_150_BIN", "vmc.out"),
)
    binary = Sys.which(executable)
    binary === nothing &&
        throw(ArgumentError("Set MVMC_150_BIN to the mVMC 1.5.0 vmc.out path"))
    binary = abspath(binary)
    version = strip(read(`$binary -v`, String))
    occursin(r"^mVMC version 1\.5\.0(?: \([^)]*\))?$", version) ||
        throw(ArgumentError("Expected mVMC 1.5.0, got $version"))
    isfile(input) || throw(ArgumentError("Missing input $input"))
    dir = dirname(abspath(input))
    args = [binary, standard ? "-s" : "-e", "./" * basename(input)]
    binary_output && insert!(args, 2, "-b")
    if opt_para !== nothing
        isfile(opt_para) || throw(ArgumentError("Missing parameter file $opt_para"))
        push!(args, abspath(opt_para))
    end
    run(Cmd(Cmd(args); dir))
    return dir
end
