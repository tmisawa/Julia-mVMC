@testset "Standard Wannier90 Hamiltonian" begin
    hub = standard_reference(joinpath("wannier90", "stan"))
    @test hub.modpara.nsite == 8
    @test [t.value for t in hub.coulomb_intra_terms] == repeat([6, 9], 4)
    @test [t.value for t in hub.coulomb_inter_terms] == fill(0.75, 4)
    @test [t.value for t in hub.exchange_terms] == fill(0.125, 4)
    @test [t.value for t in hub.hund_terms] == fill(0.125, 4)
    @test length(hub.pair_hop_terms) == 8
    @test [(t.site1, t.site2) for t in hub.pair_hop_terms[1:2]] == [(0,1), (1,0)]
    @test [t.value for t in hub.transfer_terms[1:4]] == [0.125, 0.125, 0.375, 0.375]
    @test only(t.value for t in hub.transfer_terms
               if (t.site1,t.spin1,t.site2,t.spin2) == (0,0,7,0)) == 0.25

    mktempdir() do dir
        ref = joinpath(@__DIR__, "reference", "mvmc150", "standard", "wannier90")
        for file in ("zvo_geom.dat", "zvo_hr.dat", "zvo_ur.dat", "zvo_jr.dat")
            cp(joinpath(ref, file), joinpath(dir, file))
        end
        input = joinpath(dir, "stan.in")
        base = read(joinpath(ref, "stan.in"), String)
        spin = replace(base, "Hubbard"=>"Spin", "nelec = 8"=>"2Sz = 0", "mu = 0.25"=>"")
        write(input, spin)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.modpara.nlocspin == 8
        @test isempty(data.pair_hop_terms)
        @test isempty(data.transfer_terms)
        # First inter-cell hopping gives J = 4/6 and Exchange = -J/2.
        # The same-cell (0,1) pair also includes direct exchange of 1/8.
        @test data.exchange_terms[1].value ≈ -1/3
        @test data.exchange_terms[4].value ≈ -0.03125
        @test standard_rows(joinpath(out, "wan2site.dat"))[8] == [2, 1, 0, 0, 0]

        write(input, replace(base, "lambda_J = 0.5"=>"lambda_J = 0"),
              "cutoff_t = 0.25\ncutoff_length_t = 0.8\n")
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test isempty(data.pair_hop_terms)
        @test isempty(data.exchange_terms)
        @test all(t -> (t.site1 ÷ 2) == (t.site2 ÷ 2), data.transfer_terms)
        @test count(t -> t.site1 != t.site2, data.transfer_terms) == 16

        # Restrict the active basis to one orbital, still checking every
        # record of each two-orbital block in the matrix files.
        geometry = joinpath(dir, "zvo_geom.dat")
        write(geometry, replace(read(geometry, String), "\n2\n"=>"\n1\n"))
        write(input, replace(base, "nelec = 8"=>"nelec = 4"))
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.modpara.nsite == 4
        @test length(data.coulomb_intra_terms) == 4
        @test isempty(data.hund_terms)

        write(joinpath(out, "namelist.def"), "keep")
        path = joinpath(dir, "zvo_hr.dat")
        matrix = read(path, String)
        for invalid in (
            replace(matrix, "1 2\n1\n"=>"1 0\n1\n"),
            replace(matrix, "1 2\n1\n"=>"1 2\n1 1\n"),
            replace(matrix, "-1 0 0 2 1"=>"0 0 0 2 1"),
            replace(matrix, "-1 0 0 2 1"=>"-1 0 0 3 1"),
            replace(matrix, "-1 0 0 2 1"=>"-1 0 0 2 2"),
            replace(matrix, "\n1 0 0 "=>"\n-1 0 0 "),
            matrix * "0 0 0 1 1 0 0\n",
            replace(matrix, "1 2 -0.25 0"=>"1 2 -0.25"),
            replace(matrix, "2 2 -0.5 0"=>"2 2 NaN 0"),
            replace(matrix, "\n2\n3\n"=>"\n46341\n3\n"),
            chop(matrix; tail=8),
        )
            write(path, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
            @test read(joinpath(out, "namelist.def"), String) == "keep"
        end
        write(path, matrix)
        for invalid in (replace(spin, "lambda_U = 1.5"=>"lambda_U = -1"),
                        replace(spin, "lambda_J = 0.5"=>"lambda_J = -1"),
                        spin*"cutoff_u = 10", spin*"cutoff_t_a0W = 0",
                        replace(base, "Hubbard"=>"Kondo"))
            write(input, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        write(input, spin)
        rm(joinpath(dir, "zvo_ur.dat"))
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        write(input, base)
        for invalid in ("1 0 0\n0 1 0\n0 0 1\n0\n", "1 0 0\n0 1 0\n0 0 1\n1\nNaN 0 0\n",
                        "1 0 0 extra\n", "0 1 0\0\n")
            write(geometry, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        rm(geometry)
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
    end
end

@testset "Standard Wannier90 double counting" begin
    data = standard_reference(joinpath("wannier90", "full"))
    spin_up(data) = Dict((t.site1, t.site2) => t.value for t in data.transfer_terms
                         if t.spin1 == 0 && t.spin2 == 0)
    @test spin_up(data)[(0,1)] == 0.703125

    mktempdir() do dir
        ref = joinpath(@__DIR__, "reference", "mvmc150", "standard", "wannier90")
        for name in ("zvo_geom.dat", "zvo_hr.dat", "zvo_ur.dat", "zvo_jr.dat", "zvo_dr.dat")
            cp(joinpath(ref, name), joinpath(dir, name))
        end
        input = joinpath(dir, "stan.in")
        base = read(joinpath(ref, "full.in"), String)
        for (mode, site0, site1, bond) in (
            ("none", 0.125, 0.375, 0.75),
            ("hartree_u", 2.5625, 3.0, 0.75),
            ("hartree", 2.4921875, 2.8828125, 0.75),
            ("full", 2.4921875, 2.8828125, 0.703125),
        )
            write(input, replace(base, "full"=>mode))
            out = mktempdir(dir)
            values = spin_up(parse_expert_mode_files(generate_standard_inputs(input; output_dir=out)))
            compare_standard_files(input, out)
            @test (values[(0,0)], values[(1,1)], values[(0,1)]) == (site0, site1, bond)
            @test values[(1,0)] == conj(values[(0,1)])
            @test values[(0,6)] == 1
            initial = joinpath(out, "initial.def")
            if mode == "none"
                @test !isfile(initial)
            else
                @test !occursin("initial.def", read(joinpath(out, "namelist.def"), String))
                rows = standard_rows(initial)
                @test rows[2] == ["NInitialGuess", 32]
                @test rows[6] == [0,0,0,0,0.625,0]
                @test rows[9] == [1,1,0,1,0.125,0]
                if mode == "full"
                    # Only automatic discovery skips the UHF file. An explicit
                    # VMC restart must still be a valid variational parameter set.
                    @test_throws ArgumentError run_para_opt_from_namelist(joinpath(out, "namelist.def");
                        nsteps=3, mode=:real, initial_def=initial, output_dir=mktempdir(dir))
                end
            end
        end

        # The exchange correction uses the real part of the density
        # separately. The UHF guess stores its complex conjugate on reversal.
        density = joinpath(dir, "zvo_dr.dat")
        write(density, replace(read(density, String), "1 2 0.25 0"=>"1 2 0.25 0.125",
                              "2 1 0.25 0"=>"2 1 0.25 -0.125"))
        write(input, base, "ComplexType = 1\n")
        out = mktempdir(dir)
        values = spin_up(parse_expert_mode_files(generate_standard_inputs(input; output_dir=out)))
        compare_standard_files(input, out)
        @test values[(0,1)] == 0.703125 - 0.0390625im
        rows = standard_rows(joinpath(out, "initial.def"))
        @test rows[8] == [1,0,0,0,0.125,0.0625]
        @test rows[10] == [0,0,1,0,0.125,-0.0625]

        # A missing translation block represents zero density.
        write(density, "No origin block\n2\n1\n1\n",
              join(("1 0 0 $i $j 1 0\n" for i in 1:2 for j in 1:2)))
        out = mktempdir(dir)
        values = spin_up(parse_expert_mode_files(generate_standard_inputs(input; output_dir=out)))
        compare_standard_files(input, out)
        @test values[(0,0)] == 0.125
        @test values[(0,1)] == 0.75
        @test standard_rows(joinpath(out, "initial.def"))[2] == ["NInitialGuess", 0]

        for invalid in (replace(base, "full"=>"other"), replace(base, "alpha = 0.25"=>"alpha = -1"),
                        replace(base, "alpha = 0.25"=>"alpha = 1.1"))
            write(input, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        write(input, base)
        rm(density)
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
    end
end
