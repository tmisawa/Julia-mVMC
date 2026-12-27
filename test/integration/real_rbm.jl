using MVMCOptimizers, Test
@testset "Real GeneralRBM sampling and SR" begin
    ref=joinpath(@__DIR__, "reference")
    for cal = 0:1, reweight = 0:1
        mktempdir() do dir
            input=joinpath(dir, "inputs")
            cp(joinpath(ref, "general_rbm_cmp", "inputs"), input)
            for name in ("orbitalidx", "rbm_hlayeridx", "rbm_playeridx", "rbm_phidx")
                file=joinpath(input, "$name.def")
                write(
                    file,
                    replace(read(file, String), r"ComplexType\s+1"=>"ComplexType 0"),
                )
            end
            params=joinpath(input, "modpara.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
                    r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
                    r"NVMCCalMode +\d+"=>"NVMCCalMode $cal",
                ),
            )
            open(io -> println(io, "\nreweight $reweight"), params, "a")
            initial=joinpath(input, "initial.def")
            v=String.(split(read(initial, String)))
            v[2:3:end].="0"
            write(initial, join(v, " "), "\n")
            list=joinpath(input, "namelist.def")
            if cal == 1 && reweight == 0
                data = MVMCOptimizers.MVMCExpertModeParsers.parse_expert_mode_files(list)
                data.modpara.lanczos_mode = 1
                @test_throws "Real RBM" MVMCOptimizers.validate_supported_phys_cal_data(data)
                data.modpara.lanczos_mode = 0
                data.modpara.nex_update_path = 2
                @test_throws "NExUpdatePath=2" MVMCOptimizers.validate_supported_para_opt_data(data)
                data.i_flg_orbital_general = 1
                @test_throws "FSZ" MVMCOptimizers.validate_supported_phys_cal_data(data)
            end
            output_dir=joinpath(dir, "native")
            if cal==1
                run_phys_cal_from_namelist(
                    list;
                    mode = :real,
                    opt_para = initial,
                    output_dir,
                )
            else
                run_para_opt_from_namelist(
                    list;
                    mode = :real,
                    initial_def = initial,
                    nsteps = 3,
                    output_dir,
                )
            end
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            numbers(file) = parse.(Float64, split(read(file, String)))
            for table in (cal==1 ? ("out", "cisajs", "cisajscktalt") : ("out", "opt"))
                oracle=numbers(joinpath(ref, "mvmc150", "rbm", "$(cal)_$table.dat"))
                c=table=="opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native=cal==1 ? c : replace(c, "_001"=>"")
                @test numbers(joinpath(output_dir, native)) ≈ oracle atol=1e-8 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ oracle atol=1e-8 rtol=0
                end
            end
        end
    end
end

@testset "mVMC 1.5 charge, spin and general RBM masks in one calculation" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_real", "inputs"), input)
        list = joinpath(input, "namelist.def")
        entries = readlines(list)
        extra = String[]
        for part in ("PhysLayer","HiddenLayer","PhysHidden"), family in ("Charge","Spin","General")
            name = "$(family)RBM_$part"
            push!(entries, "$name $name.def")
            general = family == "General"
            hidden = family == "Spin" ? 3 : 2
            physical = general ? ["$i $s" for i in 0:5 for s in 0:1] : string.(0:5)
            sites, count = if part == "PhysLayer"
                physical, general ? 4 : 3
            elseif part == "HiddenLayer"
                string.(0:hidden-1), hidden
            else
                ["$p $k" for p in physical for k in 0:hidden-1], general ? 6 : 5
            end
            header = "=====\nClasses $count\nComplexType 0\n=====\n=====\n"
            rows = ["$site $((i-1)%count)" for (i,site) in enumerate(sites)]
            flags = ["$k $(1-k%2)" for k in count-1:-1:0]
            tokens = split(join([rows; flags], " "))
            body = join((join(row," ") for row in Iterators.partition(tokens,7)), "\n")
            write(joinpath(input,"$name.def"), header, body, "\n")
            for _ in 1:count
                push!(extra, "$(0.003 * (length(extra)%11-5)) 0 0")
            end
        end
        write(list, join(reverse(entries), "\n"), "\n")
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NSROptItrStep +\d+" => "NSROptItrStep 3",
            r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
            r"NVMCSample +\d+" => "NVMCSample 128",
            r"NMPTrans +-?\d+" => "NMPTrans 1",
            r"NSPGaussLeg +\d+" => "NSPGaussLeg 1",
            r"RndSeed +\d+" => "RndSeed 123",
            r"DSROptRedCut +[.\d]+" => "DSROptRedCut 0.00001",
        ), "\nNneuronCharge 2\nNneuronSpin 3\nNneuronGeneral 2\n")
        initial = joinpath(input, "initial.def")
        tokens = split(read(initial, String))
        offset = 3 * (2 + 2 + 5)
        write(initial, join([tokens[1:offset]; extra; tokens[offset+1:end]], " "), "\n")
        output_dir = joinpath(dir, "native")
        run_para_opt_from_namelist(list; mode=:real, initial_def=initial, nsteps=3, output_dir)
        numbers(path) = parse.(Float64, split(read(path, String)))
        energies = numbers(joinpath(output_dir, "zvo_out.dat"))[1:6:end]
        @test energies ≈ [-3.409030996802959, -3.292361377092744, -3.275796491413355] atol=1e-8 rtol=0
        if haskey(ENV, "MVMC_150_BIN")
            run_mvmc_150(list; opt_para=initial)
            for file in ("zvo_out_001.dat", "zvo_var_001.dat", "zqp_opt.dat")
                reference = numbers(joinpath(input, "output", file))
                values = numbers(joinpath(output_dir, replace(file, "_001"=>"")))
                @test values ≈ reference atol=1e-8 rtol=1e-8
            end
        end
    end
end
