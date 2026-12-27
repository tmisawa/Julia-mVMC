using MVMCExpertModeParsers, MVMCOptimizers, Test

# Ignore padding and the sign of printed zeros, but compare every row,
# including the order of bonds, variational parameters and Green functions.
function standard_rows(path)
    map(readlines(path)) do line
        map(split(line)) do token
            something(tryparse(Float64, token), token)
        end
    end
end

function compare_standard_files(input, dir)
    haskey(ENV, "MVMC_150_DRY_BIN") || return
    generator = abspath(ENV["MVMC_150_DRY_BIN"])
    mktempdir() do reference
        run(pipeline(Cmd(`$generator $input`; dir=reference), stdout=devnull))
        names = filter(f -> endswith(f, ".def") || f == "geometry.dat", readdir(reference))
        @test readdir(dir) == names
        for name in names
            @test standard_rows(joinpath(dir, name)) == standard_rows(joinpath(reference, name))
        end
    end
end

@testset "Standard Hubbard chain" begin
    ref = joinpath(@__DIR__, "reference", "mvmc150", "standard")
    mktempdir() do dir
        input = joinpath(ref, "hubbard.in")
        list = generate_standard_inputs(input; output_dir=dir)
        compare_standard_files(input, dir)
        data = parse_expert_mode_files(list)
        @test data.modpara.nelec == 3
        @test data.modpara.nsr_opt_itr_smp == 1
        @test data.orbital_idx_matrix[3, :] == [4, 5, 0, 1, 2, 3]
        @test length(data.green_one_terms) == 12
        @test length(data.green_two_terms) == 36
        @test length(data.qp_trans) == 2
        out = joinpath(dir, "output")
        job = run_para_opt_from_namelist(list; mode=:real, nsteps=3, output_dir=out)
        @test job.status == 0
        numbers(path) = parse.(Float64, split(read(path, String)))
        @test numbers(joinpath(out, "zvo_out.dat")) ≈ numbers(joinpath(ref, "hubbard_out.dat")) rtol=0 atol=1e-9
    end

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = """
            MODEL = "Hubbard"
            lattice = chain
            L = 4
            nelec = 4
            t = 1
            V = 0.25
            // U = 4
            """
        for extra in (
            "Lsub=2\nphase0=180\nNMPTrans=-2\nComplexType=1\nOutputMode=none",
            "t' = -0.25\nt'' = 0.5\nV' = 0.5\nmu=2\nNVMCCalMode=1\nNDataQtySmp=3",
        )
            write(input, base, extra, "\n")
            out = mktempdir(dir)
            list = generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            data = parse_expert_mode_files(list)
            @test isempty(data.coulomb_intra_terms)
            @test data.modpara.nsp_gauss_leg == 8
            if data.modpara.vmc_calc_mode == 0
                @test data.orbital_sgn[3, :] == [-1, -1, 1, 1]
                @test data.qp_trans_sgn[2] == [1, 1, 1, -1]
                @test isempty(data.green_one_terms)
                @test !isfile(joinpath(out, "greentwo.def"))
                @test standard_rows(joinpath(out, "coulombinter.def"))[7] == [0, 3, 0.25]
            else
                @test data.modpara.n_data_qty_smp == 3
                @test standard_rows(joinpath(out, "trans.def"))[8] == [1, 0, 0, 0, 1.5, 0]
            end
        end
        write(input, replace(base, "L = 4" => "L = 2", "nelec = 4" => "nelec = 2"))
        out = mktempdir(dir)
        generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        @test standard_rows(joinpath(out, "trans.def"))[6] == [1, 0, 0, 0, 2, 0]
        @test standard_rows(joinpath(out, "coulombinter.def"))[6] == [0, 1, 0.5]

        # Reject unsupported settings before touching an existing calculation.
        write(joinpath(out, "namelist.def"), "keep")
        for invalid in ("Ncond = 2", "Lsub = 3", "2Sz = 2", "t0=2", "U=NaN",
                        "Lsub=1\nNMPTrans=2", "unknown=1", "missing value")
            write(input, base, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        @test read(joinpath(out, "namelist.def"), String) == "keep"
        collision = joinpath(out, "modpara.def")
        write(collision, base)
        @test_throws ArgumentError generate_standard_inputs(collision; output_dir=out)
        @test read(collision, String) == base
    end
end
