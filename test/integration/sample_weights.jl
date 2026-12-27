using MVMCOptimizers, Test

@testset "Hubbard pair at site zero and per-sample reweighting" begin
    valid = MVMCOptimizers._valid_sample_sites
    @test valid([0, 0], [1, 0, 1, 0], 2)
    @test !valid([0, 0], zeros(Int, 4), 2)
    @test !valid([0, 0], [1, 0, 0, 0], 2)
    @test !valid([0, 0, 0, 0], [1, 0, 1, 0], 2)
    @test !valid([0, -1], [1, 0, 1, 0], 2)
    @test !valid([2, 0], [1, 0, 1, 0], 2)

    # C mVMC 1.5.0 (fbe4d1da), RndSeed 1. With two electrons the
    # site-zero double occupation is exactly the frequency of idx=[0,0].
    for (mode, ncond, samples, reweight, energy, doubles) in (
        (:real, 2, 512, 0, -0.8853077308460574, 5),
        (:cmp,  2, 512, 0, -3.365451889256489 - 0.004366111499782252im, 1),
        (:real, 6,  32, 1, -2.8843314335188994, nothing),
        (:cmp,  6,  32, 1, -2.7540990073374103 - 0.4518425046672252im, nothing),
    )
        mktempdir() do dir
            input = joinpath(dir, "input")
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_$mode", "inputs"), input)
            para = joinpath(input, "modpara.def")
            write(para, replace(read(para, String),
                r"NVMCCalMode +\d+" => "NVMCCalMode 1",
                r"Ncond +\d+" => "Ncond $ncond",
                r"NSPGaussLeg +\d+" => "NSPGaussLeg 1",
                r"NVMCSample +\d+" => "NVMCSample $samples"), "\nreweight $reweight\n")
            output_dir = joinpath(dir, "out")
            job = run_phys_cal_from_namelist(joinpath(input, "namelist.def");
                mode, opt_para=joinpath(input, "initial.def"), output_dir)
            @test job.status == 0
            row = parse.(Float64, split(readline(joinpath(output_dir, "zvo_out_001.dat"))))
            @test complex(row[1], row[2]) ≈ energy atol=1e-10 rtol=0
            if !isnothing(doubles)
                lines = readlines(joinpath(output_dir, "zvo_cisajscktalt_001.dat"))
                pair = split(lines[2])
                @test parse.(Int, pair[1:8]) == [0, 0, 0, 0, 0, 1, 0, 1]
                @test parse(Float64, pair[9]) ≈ doubles/samples atol=1e-14
            end
        end
    end
end

@testset "FSZ pair at site zero and complex restart" begin
    # C mVMC v1.5.0 (fbe4d1da), vmc.out -e namelist.def initial.def.
    # With Ncond=2 this double occupation accounts for all [0, 0] samples.
    for (kind, energy, sz, sz2, doubles) in (
        (0, -3.210291919847601, -1.09765625, 2.2890625, 6),
        (1, -3.1422892899340424 - 0.049841583559775714im, -1.0703125, 2.34375, 10),
    ), reweight in 0:1
        mktempdir() do dir
            input = joinpath(dir, "input")
            cp(joinpath(@__DIR__, "reference", "hubbard_chain_fsz", "inputs"), input)
            para = joinpath(input, "modpara.def")
            write(para, replace(read(para, String),
                r"NVMCCalMode +\d+" => "NVMCCalMode 1",
                r"Ncond +\d+" => "Ncond 2",
                r"NVMCSample +\d+" => "NVMCSample 512"), "\nreweight $reweight\n")
            for name in ("orbitalidx.def", "orbitalidxpara.def")
                path = joinpath(input, name)
                write(path, replace(read(path, String), r"ComplexType +\d+" => "ComplexType $kind"))
            end
            # Increase the weight of this pair in the six-site fixture. Keep
            # the imaginary orbital values even in the ComplexType 0 case.
            restart = joinpath(input, "initial.def")
            values = String.(split(read(restart, String)))
            values[7] = "1.0"  # Gutzwiller 0
            values[7 + 3*(6 + 15)] = "1.25"  # first antiparallel orbital
            write(restart, join(values, ' '), "\n")
            output_dir = joinpath(dir, "out")
            job = run_phys_cal_from_namelist(joinpath(input, "namelist.def");
                mode=:fsz, opt_para=restart, output_dir)
            @test job.status == 0
            row = parse.(Float64, split(readline(joinpath(output_dir, "zvo_out_001.dat"))))
            @test complex(row[1], row[2]) ≈ energy atol=1e-10 rtol=0
            @test row[5:6] ≈ [sz, sz2] atol=1e-13 rtol=0
            lines = readlines(joinpath(output_dir, "zvo_cisajscktalt_001.dat"))
            pair = split(lines[2])
            @test parse.(Int, pair[1:8]) == [0, 0, 0, 0, 0, 1, 0, 1]
            @test parse(Float64, pair[9]) ≈ doubles/512 atol=1e-14
            if kind == 0
                # C uses real arithmetic for the energy while evaluating
                # the measured Green function with complex orbital values.
                one = split(readlines(joinpath(output_dir, "zvo_cisajs_001.dat"))[2])
                @test parse.(Int, one[1:4]) == [0, 0, 1, 0]
                @test parse.(Float64, one[5:6]) ≈
                      [0.018767620481980392, -0.015788021696598424] atol=1e-13 rtol=0
            end

            # Also compare the next SR step, which depends on derivatives
            # and the accepted configurations from the first sample batch.
            write(para, replace(read(para, String), "NVMCCalMode 1" => "NVMCCalMode 0"))
            out = joinpath(dir, "opt")
            opt = run_para_opt_from_namelist(joinpath(input, "namelist.def");
                mode=:fsz, nsteps=2, nsmp=1, initial_def=restart, output_dir=out)
            @test opt.status == 0
            step = parse.(Float64, split(readlines(joinpath(out, "zvo_out.dat"))[2]))
            expected = kind == 0 ? -3.266161760254379 : -3.2624577734171645 + 0.02739716384166686im
            @test complex(step[1], step[2]) ≈ expected atol=1e-10 rtol=0
        end
    end
end

@testset "Real antiparallel calculation from a complex restart" begin
    # C mVMC v1.5.0, eight spin projection points. The saved orbital values
    # participate in Green functions even when the energy is computed as real.
    mktempdir() do dir
        input = joinpath(dir, "input")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_cmp", "inputs"), input)
        para = joinpath(input, "modpara.def")
        write(para, replace(read(para, String), r"NVMCCalMode +\d+" => "NVMCCalMode 1"))
        orb = joinpath(input, "orbitalidx.def")
        write(orb, replace(read(orb, String), r"ComplexType +\d+" => "ComplexType 0"))
        out = joinpath(dir, "out")
        job = run_phys_cal_from_namelist(joinpath(input, "namelist.def");
            mode=:real, opt_para=joinpath(input, "initial.def"), output_dir=out)
        @test job.status == 0
        row = parse.(Float64, split(readline(joinpath(out, "zvo_out_001.dat"))))
        @test row[1:2] ≈ [0.5779409118577409, 0.0] atol=1e-10 rtol=0
        one = split(readlines(joinpath(out, "zvo_cisajs_001.dat"))[2])
        @test parse.(Float64, one[5:6]) ≈
              [0.24187908901858973, -0.5888791004050629] atol=1e-12 rtol=0
        two = split(readlines(joinpath(out, "zvo_cisajscktalt_001.dat"))[14])
        @test parse.(Float64, two[9:10]) ≈
              [1.301439102729478, 0.28641051294282655] atol=1e-12 rtol=0
    end
end
