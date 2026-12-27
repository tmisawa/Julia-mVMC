using MVMCExpertModeParsers: generate_standard_inputs

length(ARGS) == 1 || error("Usage: vmcdry.jl StdFace.def")
generate_standard_inputs(only(ARGS))
