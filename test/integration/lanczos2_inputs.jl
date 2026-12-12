# Shared between native/C equivalence tests and the timing probe.
function prepare_lanczos2(dir, name; samples = 256)
    reference = joinpath(@__DIR__, "reference")
    model = startswith(name, "hubbard") ? "hubbard_chain_real" : name
    root = joinpath(reference, model, "physcal_ref")
    mode = endswith(name, "cmp") ? :cmp : :real
    input = joinpath(dir, "inputs")
    cp(joinpath(root, "inputs"), input)
    list = joinpath(input, "namelist.def")
    write(list, replace(read(list, String), r"(?m)^ *(One|Two)BodyG.*\n" => ""))
    para = joinpath(input, "modpara.def")
    text = replace(
        read(para, String),
        r"NLanczosMode +[02]" => "NLanczosMode 1",
        r"NVMCSample +100" => "NVMCSample $samples",
    )
    if name != "hubbard_projected"
        text = replace(
            text,
            r"NSPGaussLeg +8" => "NSPGaussLeg 1",
            r"NMPTrans +-1" => "NMPTrans 1",
        )
    end
    if name == "hubbard_chain_cmp"
        orbital = joinpath(input, "orbitalidx.def")
        write(orbital, replace(read(orbital, String), r"ComplexType +0" => "ComplexType 1"))
    end
    write(para, text, "NLanczosStep 2\n")
    opt_para = joinpath(root, "zqp_opt.dat")
    return (; list, input, mode, opt_para)
end
