function prepare_backflow(dir, name, cal)
    ref = joinpath(@__DIR__, "reference")
    bf = joinpath(ref, "mvmc150", "bf")
    mode = name=="real" ? :real : name in ("fsz", "fixed") ? :fsz : :cmp
    input = joinpath(dir, "inputs")
    cp(joinpath(ref, "hubbard_chain_$mode", "inputs"), input)
    cp(joinpath(bf, "rangebf.def"), joinpath(input, "rangebf.def"))
    cp(joinpath(bf, mode==:real ? "bf.def" : "compact.def"), joinpath(input, "bf.def"))
    list=joinpath(input, "namelist.def")
    open(list, "a") do io
        println(io, "\nBFRange rangebf.def\nBF bf.def")
    end
    params=joinpath(input, "modpara.def")
    write(
        params,
        replace(
            read(params, String),
            r"NVMCCalMode +\d+"=>"NVMCCalMode $cal",
            r"NSPGaussLeg +\d+"=>"NSPGaussLeg 1",
            r"NVMCSample +\d+"=>"NVMCSample 256",
            r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
            r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
            r"NMPTrans +-1"=>(name=="mom" ? "NMPTrans -2" : "NMPTrans -1"),
            r"NExUpdatePath +0"=>(name=="mom" ? "NExUpdatePath 1" : "NExUpdatePath 0"),
        ),
    )
    if name=="mom"
        path=joinpath(input, "qptransidx.def")
        write(path, replace(read(path, String), r"1\s*$"=>"-1\n"))
    end
    if name=="fixed"
        cp(
            joinpath(ref, "hubbard_chain_real", "inputs", "trans.def"),
            joinpath(input, "trans.def");
            force = true,
        )
        open(io->println(io, "2Sz 2"), params, "a")
    end
    initial=joinpath(input, "initial.def")
    values=split(read(initial, String))
    # Insert BF between correlation and orbital parameters.
    offset=mode==:fsz ? 69 : 27
    block=[
        string(x) for k = 0:9 for x in (k==0 ? 0.9 : k*0.01, mode==:real ? 0 : k*0.003, 0)
    ]
    write(initial, join(vcat(values[1:offset], block, values[(offset+1):end]), " ")*"\n")
    return (; bf, input, list, initial, mode)
end
