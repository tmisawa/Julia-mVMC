using Test, MVMCOptimizers, MVMCExpertModeParsers

@testset "mVMC 1.5.0 SpinJastrow" begin
    ref = joinpath(@__DIR__, "reference")
    for (case, mode, cal) in (("hubbard", :real, 0), ("hubbard", :real, 1),
                              ("hubbard", :fsz, 1), ("heisenberg", :fsz, 1))
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(ref, "$(case)_chain_$mode", "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            write(params, replace(
                read(params, String),
                r"NSROptItrStep +\d+" => "NSROptItrStep 3",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 2",
                r"NVMCCalMode +\d+" => "NVMCCalMode $cal",
                r"NVMCSample +\d+" => "NVMCSample 100",
            ))
            spin = joinpath(input, "spin.def")
            classes = read(joinpath(ref, "hubbard_chain_real", "inputs", "jastrowidx.def"), String)
            write(spin, replace(classes, "NJastrowIdx" => "NSpinJastrowIdx"))
            values = [0.03, -0.07, 0.01, -0.04, 0.12]
            overlay = joinpath(input, "inspin.def")
            header = "-----\nNSpinJastrowIdx 5\n-----\nidx real imag\n-----\n"
            write(overlay, header, join(["$(i-1) $(values[i]) 0\n" for i in 5:-1:1]))
            write(list, "SpinJastrow spin.def\nInSpinJastrow inspin.def\n", read(list, String))
            if case == "heisenberg"
                cp(joinpath(ref, "mvmc150", "weights.def"), joinpath(input, "weights.def"))
                open(io -> println(io, "InUpdateWeight weights.def"), list, "a")
            end
            data = parse_expert_mode_files(list)
            layout = MVMCExpertModeParsers.projection_layout(data)
            @test data.spinjastrow_params == values
            @test layout.dh2_offset == layout.spinjastrow_offset + 5
            initial = joinpath(input, "initial.def")
            parts = split(read(initial, String))
            prefix = 6 + 3 * layout.spinjastrow_offset
            triples = join(["$v 0 0" for v in values], " ")
            write(initial, join(parts[1:prefix], " "), " ", triples, " ", join(parts[prefix+1:end], " "), "\n")
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            output_dir = joinpath(dir, "native")
            if cal == 1
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
            else
                run_para_opt_from_namelist(list; mode, initial_def = initial, nsteps = 3, output_dir)
            end
            numbers(path) = parse.(Float64, split(read(path, String)))
            for table in (cal == 1 ? ("out", "cisajs", "cisajscktalt") : ("out", "opt"))
                c = table == "opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native = cal == 1 ? c : replace(c, "_001" => "")
                file = "$(case)_$(mode)_$(cal)_$table.dat"
                oracle = joinpath(ref, "mvmc150", "spinjastrow", file)
                expected = numbers(oracle)
                @test numbers(joinpath(output_dir, native)) ≈ expected atol=1e-8 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ expected atol=1e-8 rtol=0
                end
            end
            if cal == 0
                flags = data.optimization_flags[2*layout.spinjastrow_offset+1:2*layout.dh2_offset]
                @test flags == repeat([true, false], 5)
                # Every allowed one-particle move, including an on-site spin flip.
                num = [1, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1]
                old = zeros(Int, layout.n_proj)
                MVMCOptimizers.make_proj_cnt!(old, num, data)
                for a in findall(==(1), num), b in findall(iszero, num)
                    moved = copy(num)
                    moved[a], moved[b] = 0, 1
                    s, i = divrem(a-1, 6)
                    t, j = divrem(b-1, 6)
                    full = similar(old)
                    MVMCOptimizers.make_proj_cnt!(full, moved, data)
                    delta = copy(old)
                    MVMCOptimizers.update_proj_cnt_fsz!(i, j, s, t, delta, delta, moved, data)
                    @test delta == full
                    if s == t
                        MVMCOptimizers.update_proj_cnt!(i, j, s, delta, old, moved, data)
                        @test delta == full
                    end
                end
                MVMCExpertModeParsers.init_parameter!(data)
                @test all(iszero, data.spinjastrow_params)
                MVMCExpertModeParsers.read_input_parameters!(data, list)
                @test data.spinjastrow_params == values
                definition = read(spin, String)
                write(spin, replace(definition, r"ComplexType +0" => "ComplexType 1"))
                @test_throws "ComplexType 0" parse_expert_mode_files(list)
                write(spin, replace(definition, r"(?m)^ +1 +0 +0$" => "1 0 2"))
                @test_throws "Invalid SpinJastrow" parse_expert_mode_files(list)
                write(spin, definition)
                write(overlay, replace(read(overlay, String), "0 0.03 0" => "0 0.03 1"))
                @test_throws "requires real" parse_expert_mode_files(list)
                open(io -> println(io, "NGrandCanonical 1"), params, "a")
                @test_throws "GC spin projection" parse_expert_mode_files(list)
                child = joinpath(output_dir, "zqp_spinjastrow_opt.dat")
                @test split(readlines(child)[2]) == ["NSpinJastrowIdx", "5"]
                averaged = MVMCExpertModeParsers.parse_indexed_input_parameter_file_strict(
                    child, 5, 5, "InSpinJastrow",
                )
                @test averaged ≈ numbers(joinpath(output_dir, "zqp_opt.dat"))[prefix+1:3:prefix+15]
                if external
                    from_c = MVMCExpertModeParsers.parse_indexed_input_parameter_file_strict(
                        joinpath(input, "output", basename(child)), 5, 5, "InSpinJastrow",
                    )
                    @test averaged ≈ from_c atol=1e-8 rtol=0
                end
            end
        end
    end
end

@testset "mVMC 1.5 packed projection tables in reverse namelist order" begin
    mktempdir() do dir
        ref = joinpath(@__DIR__, "reference")
        input = joinpath(dir, "input")
        cp(joinpath(ref, "hubbard_chain_real", "inputs"), input)
        list = joinpath(input, "namelist.def")
        entries = [readlines(list); "SpinJastrow spin.def"; "DH2 dh2.def"; "DH4 dh4.def"]
        write(list, join(reverse(entries), "\n"), "\n")
        cp(joinpath(input, "jastrowidx.def"), joinpath(input, "spin.def"))
        for file in ("dh2.def", "dh4.def")
            cp(joinpath(ref, "hubbard_chain_dh_real", "physcal_ref", "inputs", file),
               joinpath(input, file))
        end
        for (name, width) in (("gutzwilleridx",1), ("jastrowidx",1), ("spin",1),
                              ("dh2",6), ("dh4",10))
            path = joinpath(input, "$name.def")
            lines = readlines(path)
            classes = parse(Int, split(lines[2])[2])
            lines[2] = "Classes $classes"
            count = classes * width
            flags = ["$(count-i-1) $(i%2)" for i in 0:count-1]
            tokens = split(join([lines[6:end-count]; flags], " "))
            body = join((join(row, " ") for row in Iterators.partition(tokens, 5)), "\n")
            write(path, join(lines[1:5], "\n"), "\n", body, "\n")
        end
        # Insert the extra 5 spin, 6 DH2 and 10 DH4 triples before the Slater block.
        initial = joinpath(input, "initial.def")
        tokens = split(read(initial, String))
        offset = 3 * (2 + 2 + 5)
        extra = ["$(0.01i) 0 0" for i in 1:21]
        write(initial, join([tokens[1:offset]; extra; tokens[offset+1:end]], " "), "\n")
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NSROptItrStep +\d+" => "NSROptItrStep 3",
            r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
            r"NVMCSample +\d+" => "NVMCSample 128",
            r"NMPTrans +-?\d+" => "NMPTrans 1",
            r"NSPGaussLeg +\d+" => "NSPGaussLeg 1",
            r"RndSeed +\d+" => "RndSeed 123",
            r"DSROptRedCut +[.\d]+" => "DSROptRedCut 0.00001",
        ))
        output_dir = joinpath(dir, "native")
        run_para_opt_from_namelist(list; mode=:real, initial_def=initial, nsteps=3, output_dir)
        numbers(path) = parse.(Float64, split(read(path, String)))
        energies = numbers(joinpath(output_dir, "zvo_out.dat"))[1:6:end]
        @test energies ≈ [-1.597041971174893, -2.289695516640410, -2.156314085748817] atol=1e-8 rtol=0
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list; opt_para=initial)
            for file in ("zvo_out_001.dat", "zvo_var_001.dat", "zqp_opt.dat")
                reference = numbers(joinpath(input, "output", file))
                values = numbers(joinpath(output_dir, replace(file, "_001" => "")))
                @test values ≈ reference atol=1e-8 rtol=1e-8
            end
        end
    end
end
