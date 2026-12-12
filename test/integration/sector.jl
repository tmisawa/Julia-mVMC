using Test
using MVMCOptimizers

@testset "t-J and doublon-only sectors" begin
    root=joinpath(@__DIR__, "reference")
    for path = 4:6, mode in (:real, :cmp), cal = 0:1
        mktempdir() do dir
            input=joinpath(dir, "input")
            cp(joinpath(root, "hubbard_chain_$mode", "inputs"), input)
            list=joinpath(input, "namelist.def")
            params=joinpath(input, "modpara.def")
            initial=joinpath(input, "initial.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"Ncond +\d+"=>"Ncond 4",
                    r"NExUpdatePath +\d+"=>"NExUpdatePath $path",
                    r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
                    r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
                    r"NVMCCalMode +\d+"=>"NVMCCalMode $cal",
                ),
            )
            output_dir=joinpath(dir, "native")
            if cal==0
                run_para_opt_from_namelist(
                    list;
                    mode,
                    nsteps = 3,
                    initial_def = initial,
                    output_dir,
                )
            else
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
            end
            external=haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial)
            numbers(file) = parse.(Float64, split(read(file, String)))
            for table in (cal==0 ? ("out", "opt") : ("out", "cisajs", "cisajscktalt"))
                expected=numbers(
                    joinpath(root, "mvmc150", "sector", "$path$mode$(cal)_$table.dat"),
                )
                c=table=="opt" ? "zqp_opt.dat" : "zvo_$(table)_001.dat"
                native=cal==0 ? replace(c, "_001"=>"") : c
                @test numbers(joinpath(output_dir, native)) ≈ expected atol=1e-9 rtol=0
                if external
                    @test numbers(joinpath(input, "output", c)) ≈ expected atol=1e-9 rtol=0
                end
            end
            if cal==1
                write(
                    params,
                    replace(
                        read(params, String),
                        r"NLanczosMode +0"=>"NLanczosMode 1",
                        r"NVMCSample +100"=>"NVMCSample 256",
                    ),
                    "\nNLanczosSupportMode 1\n",
                )
                if path==6
                    # Avoid the constant-energy state of uniform on-site U.
                    onsite=joinpath(input, "coulombintra.def")
                    write(
                        onsite,
                        replace(read(onsite, String), "4.000"=>"6.000"; count = 1),
                    )
                end
                run_phys_cal_from_namelist(list; mode, opt_para = initial, output_dir)
                external && run_mvmc_150(list; opt_para = initial)
                for table in ("ls_qqqq", "ls_out")
                    expected=numbers(
                        joinpath(root, "mvmc150", "sector", "$path$mode$(cal)_$table.dat"),
                    )
                    file="zvo_$(table)_001.dat"
                    @test numbers(joinpath(output_dir, file)) ≈ expected atol=1e-8 rtol=0
                    if external
                        @test numbers(joinpath(input, "output", file)) ≈ expected atol=1e-8 rtol=0
                    end
                end
            end
        end
    end
end
