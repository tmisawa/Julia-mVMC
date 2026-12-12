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
