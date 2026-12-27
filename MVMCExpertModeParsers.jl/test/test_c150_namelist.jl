using Test
using MVMCExpertModeParsers
using MVMCExpertModeParsers: parse_namelist_content, read_input_parameters!

@testset "mVMC 1.5 namelist keyword matching" begin
    for key in ("LocSpin", "TransSym", "LsInterAll", "BFRange", "InOrbitalParallel",
                "OrbitalAntiParallel", "OrbitalGeneral", "InUpdateWeight", "OptTrans",
                "SpinJastrow", "InJastrow", "QPTrans", "DoublonHolon2Site", "DoublonHolon4Site")
        @test parse_namelist_content("$(lowercase(key)) Dir/Test.def # note") == [(key, "Dir/Test.def")]
    end
    for prefix in ("", "In"), family in ("Charge", "Spin", "General"),
        section in ("PhysLayer", "HiddenLayer", "PhysHidden")
        key = "$prefix$(family)RBM_$section"
        @test parse_namelist_content("$(uppercase(key)) File.def") == [(key, "File.def")]
    end
    @test_throws "Duplicate Trans" parse_namelist_content("Trans a.def\ntRANS b.def")
    @test_throws "unknown keyword" parse_namelist_content("StrayKey a.def")
    @test_throws "missing filename" parse_namelist_content("InGutzwiller")
end

@testset "mVMC 1.5 real correlation headers and named overlays" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        write(joinpath(dir, "Para.def"), "Nsite 2\nNe 1\nNMPTrans 1\n")
        write(joinpath(dir, "Trans.def"), "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0\n0 1 1\n")
        classes = joinpath(dir, "Classes.def")
        params = joinpath(dir, "Values.def")
        for factor in ("Gutzwiller", "Jastrow", "SpinJastrow")
            write(list, "mOdPaRa Para.def\ntranssym Trans.def\n",
                  "$(lowercase(factor)) Classes.def\nIn$(uppercase(factor)) Values.def\n")
            rows = factor == "Gutzwiller" ? "0 0\n1 0\n" : "0 1 0\n1 0 0\n"
            header = "===\nN$(factor)Idx 1\nComplexType 0\n===\n===\n"
            definition = header * rows * "0 1\n"
            write(classes, definition)
            write(params, header, "0 1.5 0\n")
            data = parse_expert_mode_files(list)
            values = factor == "Gutzwiller" ? data.gutzwiller_terms :
                     factor == "Jastrow" ? data.jastrow_terms : nothing
            value() = isnothing(values) ? data.spinjastrow_params[1] : first(values).value
            @test value() == 1.5
            write(params, header, "0 0.75 0\n")
            read_input_parameters!(data, list; strict=true)
            @test value() == 0.75
            write(params, header, "0 1.5 1e-15\n")
            @test_throws ErrorException parse_expert_mode_files(list)
            write(params, replace(header, "Idx 1" => "Idx 2"), "0 1.5 0\n")
            @test_throws "header count mismatch" parse_expert_mode_files(list)
            write(params, header, "0 1.5 0\n")
            for bad in ("0", "-1", "bad", "2147483648")
                write(classes, replace(definition, "Idx 1" => "Idx $bad"))
                @test_throws ErrorException parse_expert_mode_files(list)
            end
            write(classes, replace(definition, "ComplexType 0" => "complextype 1"))
            @test_throws "ComplexType 0" parse_expert_mode_files(list)
            write(classes, replace(definition, "ComplexType 0" => "==="))
            @test parse_expert_mode_files(list).modpara.nsite == 2
        end
    end
end

@testset "C 1.5 projection records and positional flags" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        write(joinpath(dir, "para.def"), "Nsite 3\nNe 1\nNMPTrans 1\n")
        write(joinpath(dir, "qp.def"),
              "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0\n0 1 1\n0 2 2\n")
        header = "===\nParameters 2\nKind 0\n===\n===\n"
        mappings = "0 1 0 0 2\n1 1 0 0 1 2\n0 2 0 1 2 1 0"
        for factor in ("Gutzwiller", "Jastrow", "SpinJastrow")
            write(list, "ModPara para.def\nTransSym qp.def\n$factor class.def\n")
            file = joinpath(dir, "class.def")
            body = factor == "Gutzwiller" ? "2 1 1\n0 0 0" : mappings
            for flags in ("1 0 0 1", "0 0\n0 1", "97\n0 4 1")
                write(file, header, body, " ", flags, "\n")
                data = parse_expert_mode_files(list)
                @test data.optimization_flags == Bool[0,0,1,0]
                if factor == "Gutzwiller"
                    @test data.gutzwiller_idx == [0,0,1]
                else
                    table = factor == "Jastrow" ? data.jastrow_idx : data.spinjastrow_idx
                    @test table == [-1 0 1; 0 -1 0; 1 0 -1]
                end
            end
            for invalid in ("", "0 1", "0 1 1", "0 1 1 0 2 0", "0 1 2147483648 0")
                write(file, header, body, " ", invalid, "\n")
                @test_throws ErrorException parse_expert_mode_files(list)
            end
        end
    end
end

@testset "mVMC 1.5 RBM dimensions and positional masks" begin
    mktempdir() do dir
        list = joinpath(dir, "namelist.def")
        file = joinpath(dir, "layer.def")
        write(joinpath(dir, "para.def"), "Nsite 2\nNe 1\nNMPTrans 1\n",
              "NneuronCharge 3.5\nNneuronSpin 3e0\nNneuronGeneral 3\n")
        write(joinpath(dir, "qp.def"), "===\nNQPTrans 1\n===\n===\n===\n0 1\n0 0 0\n0 1 1\n")
        for family in ("Charge","Spin","General"), part in ("PhysLayer","HiddenLayer","PhysHidden")
            name = "$(family)RBM_$part"
            write(list, "$name layer.def\nModPara para.def\nTransSym qp.def\n")
            physical = family == "General" ? ["0 0","0 1","1 0","1 1"] : ["0","1"]
            sites = part == "HiddenLayer" ? ["0","1","2"] :
                    part == "PhysLayer" ? physical : ["$p $h" for p in physical for h in 0:2]
            rows = ["$site 0" for site in reverse(sites)]
            header = "===\nClasses 2\nKind 1\n===\n===\n"
            write(file, header, join(rows, " "), " 1 0\n0 1\n")
            data = parse_expert_mode_files(list)
            @test MVMCExpertModeParsers.count_rbm_parameters(data) == 2
            @test data.optimization_flags == Bool[0,0,1,1]
            write(file, replace(header, "Kind 1"=>"==="), join(rows, "\n"), " 1 1 0 0")
            @test parse_expert_mode_files(list).optimization_flags == Bool[1,0,0,0]
            for bad in (rows[1:end-1], [rows[2:end]; rows[end]], [first(sites)*" 2"; rows[2:end]])
                write(file, header, join(bad, " "), " 0 1 1 1\n")
                @test_throws ErrorException parse_expert_mode_files(list)
            end
            write(file, header, join(rows, "\n"), "\n0 1\n")
            @test_throws ErrorException parse_expert_mode_files(list)
        end
    end
end
