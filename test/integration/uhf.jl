using Test
using MVMCExpertModeParsers: generate_standard_inputs

include(joinpath(@__DIR__, "..", "..", "tool", "uhf.jl"))

@testset "ComplexUHF" begin
    mktempdir() do dir
        path(name) = joinpath(dir, name)
        function definition(name, keyword, count, rows)
            write(path(name), "===\n$keyword $count\n===\n===\n===\n", rows)
        end
        function modpara(electrons; steps=200)
            write(path("modpara.def"), """
                --------------------
                Model_Parameters 0
                --------------------
                VMC_Cal_Parameters
                --------------------
                CDataFileHead zvo
                CParaFileHead zqp
                --------------------
                Nsite 2
                $electrons
                2Sz 0
                IterationMax $steps
                RndSeed 123
                """)
        end
        list = path("namelist.def")
        base = "ModPara modpara.def\nLocSpin loc.def\nTrans trans.def\nInitial init.def\n"
        ap = "Orbital ap.def\n"
        hubbard = base * "CoulombIntra intra.def\n"
        write(list, hubbard * ap)
        definition("loc.def", "NlocalSpin", 0, "0 0\n1 0\n")
        definition("intra.def", "NCoulombIntra", 2, "0 1\n1 1\n")
        definition("init.def", "NInitial", 4, "0 0 0 0 0.5\n1 0 1 0 0.5\n0 1 0 1 0.5\n1 1 1 1 0.5\n")
        hopping = "0 0 1 0 1\n1 0 0 0 1\n0 1 1 1 1\n1 1 0 1 1\n"
        definition("trans.def", "NTransfer", 4, hopping)
        definition("ap.def", "NOrbitalIdx", 2, "0 0 0\n0 1 1\n1 0 1\n1 1 0\n0 1\n1 1\n")
        run_model() = ComplexUHF.run_uhf("namelist.def"; directory=dir)
        read_model() = ComplexUHF.read_model(list, dir)
        modpara("Ncond 2")
        result = run_model()
        @test result.converged
        @test result.num ≈ 2
        @test result.energy ≈ -1.5
        @test result.vals ≈ [-0.5, -0.5, 1.5, 1.5]
        @test result.G ≈ [0.5 0.5 0 0; 0.5 0.5 0 0; 0 0 0.5 0.5; 0 0 0.5 0.5]
        @test parse(Float64, read(path("zvo_gap.dat"), String)) ≈ 2
        @test countlines(path("zvo_UHF_cisajs.dat")) == 16
        @test countlines(path("zvo_check.dat")) == result.step + 2
        @test countlines(path("zqp_APOrbital_opt.dat")) == 7
        @test all(readlines(path("zqp_AP_Fij.dat"))) do line
            abs(parse(Float64, split(line)[3])) ≈ 0.5
        end
        write(list, hubbard * "OrbitalAntiParallel ap.def\nOneBodyG green.def\n")
        @test_throws ErrorException read_model()
        definition("green.def", "NCisAjs", 1, "0 0 1 1\n")
        @test_throws ErrorException read_model()
        definition("green.def", "NCisAjs", 1, "0 0 1 0\n")
        @test read_model().maps[1].kind == :AP
        write(list, hubbard * ap)

        for electrons in ("Ne 1", "Nelectron 1", "Ne 1.0", "Nelectron 1.75", "Ncond 2e0")
            modpara(electrons)
            @test run_model().G == result.G
        end
        modpara("Ncond 2.9"; steps="2e2")
        write(path("modpara.def"), replace(read(path("modpara.def"), String),
              "Nsite 2" => "Nsite 2.75", "2Sz 0" => "2Sz -0.9",
              "RndSeed 123" => "RndSeed -123.9\nEPS 1e1\nEpsSlater 6.5\nPrint 0.1"))
        model = read_model()
        @test (model.n, model.occupied, model.steps, model.seed) == (2, 2, 200, -123)
        @test model.noise == 1e-6
        @test run_model().G == result.G
        if haskey(ENV, "MVMC_UHF_BIN")
            bin = abspath(ENV["MVMC_UHF_BIN"])
            run(pipeline(Cmd(`$bin namelist.def`; dir=dir), stdout=devnull))
            @test parse(Float64, split(readline(path("zvo_result.dat")))[2]) ≈ result.energy
        end
        for field in ("NaN", "Inf", "2147483648", "-2147483649")
            modpara("Ncond $field")
            @test_throws ErrorException read_model()
        end
        modpara("Ncond 2\n2Sz -1.5")  # A second 2Sz record cannot undo this error.
        @test_throws ErrorException read_model()
        for electrons in ("", "Ncond -2", "Ncond 0", "Ncond 1", "Ncond 4", "Ne 2")
            modpara(electrons)
            @test_throws ErrorException read_model()
        end
        definition("loc.def", "NlocalSpin", 1, "0 1\n1 0\n")
        for electrons in ("Ne 1", "Ncond 1")
            modpara(electrons)
            @test read_model().occupied == 2
        end
        for rows in ("0 1\n0 0\n", "0 0\n1 0\n", "0 1\n2 0\n")
            definition("loc.def", "NlocalSpin", 1, rows)
            @test_throws ErrorException read_model()
        end
        definition("loc.def", "NlocalSpin", 0, "0 0\n1 0\n")
        modpara("Ncond 2")
        for count in (-1, 3, 5)
            definition("trans.def", "NTransfer", count, hopping)
            @test_throws ErrorException read_model()
        end
        for row in ("0 2 1 1 1", "0 1 2 1 1", "0 1 1 1", "0 1 1 1 NaN")
            definition("trans.def", "NTransfer", 1, "$row\n")
            @test_throws ErrorException read_model()
        end
        definition("trans.def", "NTransfer", 4, hopping)
        modpara("Ncond 2"; steps=1)
        @test !run_model().converged
        @test countlines(path("zvo_check.dat")) == 2
        @test_throws ErrorException ComplexUHF.diagonalize!(fill(complex(NaN), 2, 2), 0)

        # n_i² = n_i, and c†_i c_j c†_j c_i includes a one-body contraction.
        write(list, base * "InterAll inter.def\n")
        modpara("Ncond 1")
        definition("inter.def", "NInterAll", 2, "0 0 0 0 0 0 0 0 1\n0 0 1 0 1 0 0 0 2\n")
        model = read_model()
        H = ComplexUHF.hamiltonian!(similar(model.initial), model, model.initial)
        @test H[1,1] ≈ 2
        @test H[2,2] ≈ -1
        @test model.occupied == 1

        # The imaginary hopping phase fixes the orientation of <c†_i c_j>.
        modpara("Ncond 2")
        definition("trans.def", "NTransfer", 4, "0 0 1 0 0 1\n1 0 0 0 0 -1\n0 1 1 1 1\n1 1 0 1 1\n")
        definition("p.def", "NOrbitalP", 1, "0 1 0\n")
        write(list, base * ap * "OrbitalParallel p.def\n")
        state = run_model()
        @test state.G[1,2] ≈ -0.5im
        @test countlines(path("zqp_P_Fij.dat")) == 2
        @test countlines(path("zqp_POrbital_opt.dat")) == 7
        definition("general.def", "NOrbitalIdx", 6,
                   "0 0 1 0 0\n0 0 0 1 1\n0 0 1 1 2\n1 0 0 1 3\n1 0 1 1 4\n0 1 1 1 5\n")
        write(list, base * "OrbitalGeneral general.def\n")
        @test run_model().G == state.G
        F = zeros(ComplexF64, 4, 4)
        for line in eachline(path("zqp_General_Fij.dat"))
            i, j, re, im = split(line)
            F[parse(Int,i)+1,parse(Int,j)+1] = complex(parse(Float64,re), parse(Float64,im))
        end
        @test F ≈ -transpose(F)
        @test F * F' ≈ conj(state.G) atol=2e-6

        # C mVMC 1.5.0 ComplexUHF reference, including SFMT initialization
        # and a complex transfer with all six interaction channels active.
        definition("trans.def", "NTransfer", 6,
                   "0 0 1 0 0.3 1\n1 0 0 0 0.3 -1\n0 1 1 1 1\n1 1 0 1 1\n0 0 0 0 0.1\n1 1 1 1 -0.2\n")
        definition("intra.def", "NCoulombIntra", 2, "0 0.03\n1 0.02\n")
        definition("inter.def", "NInterAll", 2, "0 0 0 0 0 0 0 0 1\n0 0 1 0 1 0 0 0 0.06\n")
        open(list, "w") do io
            print(io, replace(hubbard, "Initial init.def\n" => ""), "InterAll inter.def\n")
            for key in ("Hund", "CoulombInter", "Exchange", "PairHop")
                definition("$key.def", "N$key", 1, "0 1 0.06\n")
                println(io, "$key $key.def")
            end
        end
        state = run_model()
        @test state.converged && state.step == 31
        @test state.energy ≈ -1.517561051278 atol=1e-10
        @test state.vals ≈ [-0.8499639215, -0.6126113028, 1.1328460076, 1.5980656444] atol=2e-10
        @test state.G[1,2] ≈ 0.1058046701 - 0.4403973013im atol=1e-10
        first_step = parse.(Float64, split(readlines(path("zvo_check.dat"))[2]))
        @test first_step[2:3] ≈ [0.176353366244, -1.631474177653] atol=1e-10
    end
end

@testset "ComplexUHF reads the Wannier90 initial density" begin
    mktempdir() do dir
        input = joinpath(@__DIR__, "reference", "mvmc150", "standard", "wannier90", "full.in")
        list = generate_standard_inputs(input; output_dir=dir)
        uhf = joinpath(dir, "uhf.def")
        write(uhf, read(list, String), "Initial initial.def\n")
        model = ComplexUHF.read_model(uhf, dir)
        @test model.initialized
        @test model.initial[1:2,1:2] == [0.625 0.125; 0.125 0.375]
        @test model.initial[9:10,9:10] == model.initial[1:2,1:2]
    end
end
