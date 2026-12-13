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
