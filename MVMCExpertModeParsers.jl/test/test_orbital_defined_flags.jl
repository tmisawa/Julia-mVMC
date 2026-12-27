using Test, MVMCExpertModeParsers

@testset "orbital flags follow the independent C AP/P complex sum" begin
    # Literal defined-slot expectations from readdef.c GetInfoOpt and
    # GetInfoOptOrbitalParalell. False in unwritten AP slots is a safe extension.
    for (ap_complex, p_complex) in ((false, false), (true, false),
                                    (false, true), (true, true))
        d = MVMCExpertModeParsers.ExpertModeData()
        d.modpara.complex_flag = 1 # must not determine orbital masks
        d.i_flg_orbital_anti_parallel = 1
        d.i_flg_orbital_parallel = 1
        d.n_orbital_anti_parallel = 2
        d.modpara.n_orbital_idx = 4
        d.orbital_terms = [
            MVMCExpertModeParsers.OrbitalTerm(0, 1, 0, 0.0im, ap_complex),
            MVMCExpertModeParsers.OrbitalTerm(1, 0, 1, 0.0im, ap_complex),
            MVMCExpertModeParsers.OrbitalTerm(0, 1, 2, 0.0im, p_complex),
            MVMCExpertModeParsers.OrbitalTerm(0, 1, 3, 0.0im, p_complex),
        ]
        d.optimization_flags = trues(8) # expose stale imaginary flags
        MVMCExpertModeParsers.set_orbital_opt_flags!(d, Dict(0=>1, 1=>0, 2=>0, 3=>0);
            orbital_complex = ap_complex || p_complex)
        c = ap_complex || p_complex
        @test d.optimization_flags == Bool[1,c,0,0,0,c,0,c]
    end
end

@testset "actual AP/P file declarations determine masks" begin
    for (ap, p) in ((0,0), (1,0), (0,1), (1,1), (2,0), (0,2))
        mktempdir() do dir
            for (name, declaration, count, body) in (
                ("ap.def", ap, 2, "0 1 0\n1 0 1\n0 1\n1 0\n"),
                ("p.def", p, 1, "0 1 0\n0 0\n"))
                write(joinpath(dir,name), "=====\nNOrbitalIdx $count\nComplexType $declaration\n=====\n=====\n$body")
            end
            list = joinpath(dir, "namelist.def")
            write(list, "OrbitalParallel p.def\nOrbitalAntiParallel ap.def\n")
            d = parse_expert_mode_files(list)
            @test d.n_orbital_anti_parallel == 2
            @test [t.idx for t in d.orbital_terms] == [0,1,2,3]
            c = ap + p > 0
            @test d.optimization_flags == Bool[1,c,0,0,0,c,0,c]
        end
    end
end

@testset "C 1.5 orbital block order and positional OptFlag pairs" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        ap = joinpath(dir, "ap.def")
        par = joinpath(dir, "p.def")
        write(joinpath(dir, "mod.def"), "Nsite 2\nNe 1\nNMPTrans 1\n")
        write(joinpath(dir, "loc.def"), "===\nNlocalSpin 0\n===\n===\n===\n0 0\n1 0\n")
        write(joinpath(dir, "qp.def"), "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0\n0 1 1\n")
        base = "ModPara mod.def\nLocSpin loc.def\nTransSym qp.def\n"
        header = "===\nSites 2\nComplexType 1\n===\n===\n"
        pairs = "0 0 0\n0 1 1\n1 0 1\n1 1 0\n"
        write(ap, header, pairs, "1 0 0 1\n")
        write(par, header, "0 1 1\n1\n1 0 0\n")
        read_list() = parse_expert_mode_files(list; require_run_files=true)
        for name in ("Orbital", "OrbitalAntiParallel")
            for files in ("$name ap.def\nOrbitalParallel p.def\n",
                          "OrbitalParallel p.def\n$name ap.def\n")
                write(list, base, files)
                d = read_list()
                @test d.modpara.n_orbital_idx == 6
                @test [t.idx for t in d.orbital_terms] == [0,1,1,0,4,5]
                @test d.optimization_flags == Bool[0,0,1,1,1,1,1,1,0,1,0,1]
            end
        end
        for files in ("", "OrbitalParallel p.def\n")
            write(list, base, files)
            @test_throws ErrorException read_list()
        end
        write(list, base, "Orbital ap.def\n")
        for bad in ("", "0 1\n", "1 0 0", "0 1 1 0 2 0")
            write(ap, header, pairs, bad)
            @test_throws ErrorException read_list()
        end
        for bad in (replace(header, "Sites 2" => "Sites 0") * pairs,
                    header * replace(pairs, "0 1 1" => "0 2 1"),
                    header * replace(pairs, "1 1 0\n" => ""))
            write(ap, bad, "0 1\n1 0\n")
            @test_throws ErrorException read_list()
        end
    end
end
