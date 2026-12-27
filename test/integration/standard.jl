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
        for file in ("zvo_geom.dat", "zvo_hr.dat", "zvo_ur.dat", "zvo_jr.dat", "zvo_dr.dat")
            src = joinpath(dirname(input), file)
            isfile(src) && cp(src, joinpath(reference, file))
        end
        run(pipeline(Cmd(`$generator $input`; dir=reference), stdout=devnull))
        names = filter(readdir(reference)) do f
            endswith(f, ".def") || f in ("geometry.dat", "wan2site.dat", "lattice.gp", "lattice.xsf")
        end
        @test readdir(dir) == names
        for name in names
            @test standard_rows(joinpath(dir, name)) == standard_rows(joinpath(reference, name))
        end
    end
end

function standard_reference(model; mode=:real)
    ref = joinpath(@__DIR__, "reference", "mvmc150", "standard")
    mktempdir() do dir
        input = joinpath(ref, "$model.in")
        list = generate_standard_inputs(input; output_dir=dir)
        compare_standard_files(input, dir)
        out = joinpath(dir, "output")
        job = run_para_opt_from_namelist(list; mode, nsteps=3, output_dir=out)
        @test job.status == 0
        numbers(path) = parse.(Float64, split(read(path, String)))
        @test numbers(joinpath(out, "zvo_out.dat")) ≈ numbers(joinpath(ref, "$(model)_out.dat")) rtol=0 atol=1e-9
        return parse_expert_mode_files(list)
    end
end

@testset "Standard lattice plots" begin
    ref = joinpath(@__DIR__, "reference", "mvmc150", "standard")
    mktempdir() do dir
        generate_standard_inputs(joinpath(ref, "kondo.in"); output_dir=dir)
        gp = readlines(joinpath(dir, "lattice.gp"))
        @test !isfile(joinpath(dir, "lattice.xsf"))
        # The negative periodic image of site zero is the previous itinerant site.
        @test gp[17:19] == [
            "set label \"4\" at 0.000000, 0.000000 center front",
            "set label \"7\" at 0.000000, -1.000000 center front",
            "set arrow from 0.000000, 0.000000 to 0.000000, -1.000000 nohead ls 1",
        ]
        @test count(line -> endswith(line, "nohead ls 1"), gp) == 8
        @test count(line -> endswith(line, "nohead ls 2"), gp) == 8
        @test last(gp) == "pause -1"
    end
    mktempdir() do dir
        generate_standard_inputs(joinpath(ref, "pyrochlore.in"); output_dir=dir)
        xsf = standard_rows(joinpath(dir, "lattice.xsf"))
        @test !isfile(joinpath(dir, "lattice.gp"))
        @test xsf[5] == [1.0, 1.0, 0.0]
        @test xsf[6] == ["CONVVEC"]
        @test xsf[10:11] == [["PRIMCOORD"], [8, 1]]
        @test xsf[13] == ["H", 0.0, 0.25, 0.25]
        @test length(xsf) == 19
    end
    mktempdir() do dir
        # Check all destinations before installing the generated Expert inputs.
        input = joinpath(dir, "lattice.gp")
        cp(joinpath(ref, "kondo.in"), input)
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=dir)
        @test read(input) == read(joinpath(ref, "kondo.in"))
        @test readdir(dir) == ["lattice.gp"]
    end
end

@testset "Standard Hubbard chain" begin
    data = standard_reference("hubbard")
    @test data.modpara.nelec == 3
    @test data.modpara.nsr_opt_itr_smp == 1
    @test data.orbital_idx_matrix[3, :] == [4, 5, 0, 1, 2, 3]
    @test length(data.green_one_terms) == 12
    @test length(data.green_two_terms) == 36
    @test length(data.qp_trans) == 2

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
        for invalid in ("Ncond = 2", "Lsub = 3", "2Sz = 3", "t0=2", "U=NaN",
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

@testset "Standard spin and Kondo chains" begin
    spin = standard_reference("spin")
    @test spin.modpara.nlocspin == spin.modpara.nsite == 6
    @test spin.modpara.nex_update_path == 2
    @test length(spin.green_one_terms) == 2
    @test length(spin.green_two_terms) == 36
    @test spin.exchange_terms[2].value == -0.125
    @test spin.hund_terms[2].value == -0.125
    @test spin.coulomb_inter_terms[2].value == -0.0625
    @test !any(spin.optimization_flags[1:2])

    kondo = standard_reference("kondo")
    @test kondo.modpara.nlocspin == 4
    @test kondo.modpara.nsite == 8
    @test kondo.modpara.nex_update_path == 1
    @test length(kondo.green_one_terms) == 26
    @test length(kondo.green_two_terms) == 96
    @test kondo.qp_trans[2] == [1, 2, 3, 0, 5, 6, 7, 4]
    @test kondo.orbital_idx_matrix[[1, 5], [1, 5]] == [0 2; 1 3]
    @test all(t -> t.site1 == t.site2 + 4 && t.value == -2, kondo.exchange_terms)

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = "lattice=chain\nmodel=Spin\nL=4\n2Sz=0\n"
        write(input, base, "Jx=0.5\nJy=0.5\nJz=1\nh=1\nphase0=180\n")
        out = mktempdir(dir)
        list = generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        data = parse_expert_mode_files(list)
        @test first(data.exchange_terms).value == -0.25
        @test first(data.hund_terms).value == -0.5
        @test [t.value for t in data.transfer_terms[1:2]] == [0.5, -0.5]
        for extra in ("J=1\nJz=2", "Jx=0.5", "J0=1\nJ=1", "nelec=2", "U=1", "t=1")
            write(input, base, extra)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end

        # A second-neighbor bond on the two-site ring is an on-site term.
        write(input, replace(base, "L=4" => "L=2"), "J=1\nJ'=0.75\nD=0.125\n")
        out = mktempdir(dir)
        generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        @test standard_rows(joinpath(out, "exchange.def"))[6] == [0, 0, -0.375]
        @test standard_rows(joinpath(out, "hund.def"))[6] == [0, 0, -0.4375]

        # Odd Ncond is valid if adding the local spins gives an even total.
        base = "model=KondoLattice\nlattice=chain\nL=3\nJ=4\nt=1\nNMPTrans=-3\nphase0=180\n"
        write(input, base, "Ncond=3\n")
        out = mktempdir(dir)
        list = generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        data = parse_expert_mode_files(list)
        @test data.modpara.nelec == 3
        @test data.qp_trans_sgn[2] == [1, 1, -1, 1, 1, -1]
        write(input, base, "Ncond=2\n")
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
    end
end

@testset "One-cell Standard Kondo models" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        for (model, lattice) in (("Kondo", "chain"), ("KondoGC", "square\nW=1"))
            write(input, """
                Model=$model
                Lattice=$lattice
                L=1
                Ncond=1
                t=1
                U=3
                mu=0.75
                h=-0.03
                J=1.7
                NVMCCalMode=1
                NVMCSample=64
                NVMCWarmUp=8
                RndSeed=4142023
                """)
            out = mktempdir(dir)
            list = generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            data = parse_expert_mode_files(list)
            @test data.modpara.nsite == 2
            @test data.modpara.nlocspin == data.modpara.nelec == 1
            @test only(data.qp_trans) == [0, 1]
            if model == "Kondo"
                output_dir = mktempdir(dir)
                result = run_phys_cal_from_namelist(list; mode=:real, opt_para=nothing, output_dir)
                @test result.status == 0
                # The two periodic hops are on-site. The spin singlet
                # has exchange energy -3J/4 and no Zeeman contribution.
                path = joinpath(output_dir, "zvo_out_001.dat")
                energy = parse(Float64, first(split(read(path, String))))
                @test energy ≈ -2 - 0.75 - 3*1.7/4 atol=1e-11
            end
        end
        write(input, "Model=Hubbard\nLattice=chain\nL=1\nNcond=2\n")
        @test_throws "at least two sites" generate_standard_inputs(input; output_dir=mktempdir(dir))
    end
end

@testset "Standard parallel pairing" begin
    fixed = standard_reference("hubmz"; mode=:fsz)
    @test fixed.modpara.two_sz == 2
    @test fixed.i_flg_orbital_parallel == 1
    @test fixed.n_orbital_anti_parallel == 12
    @test fixed.modpara.n_orbital_idx == 22
    @test fixed.orbital_sgn[1, 5] == -1
    free = standard_reference("kondogc"; mode=:fsz)
    @test !free.modpara.grand_canonical
    @test free.modpara.nelec == 4
    @test free.modpara.two_sz == -1
    @test free.modpara.nex_update_path == 3

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = "model=SpinGC\nlattice=chain\nL=6\nLsub=2\nJ=1\nphase0=180\n"
        write(input, base, "ComplexType=0\n")
        out = mktempdir(dir)
        list = generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        split_data = parse_expert_mode_files(list)
        @test split_data.orbital_sgn[1, 5] == 1
        @test all(t -> !t.is_complex, split_data.orbital_terms)
        # Switch to the alternative table as described in namelist.def.
        lines = filter(line -> !startswith(strip(line), "Orbital"), readlines(list))
        write(list, replace(join(lines, "\n"), "# OrbitalGeneral" => "OrbitalGeneral"))
        general = parse_expert_mode_files(list)
        @test general.i_flg_orbital_parallel == 0
        @test general.i_flg_orbital_general == 1
        @test general.orbital_sgn == split_data.orbital_sgn
        # Parallel parameters are interleaved in the split input. The
        # general input stores all up-up entries before down-down entries.
        function general_id(index)
            index < 12 && return index
            k, spin = divrem(index - 12, 2)
            return 12 + k + 5spin
        end
        @test general.orbital_idx_matrix == general_id.(split_data.orbital_idx_matrix)
        for extra in ("2Sz=0", "NSPGaussLeg=2", "NSPStot=1")
            write(input, base, extra)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        spin = replace(base, "SpinGC" => "Spin")
        for extra in ("", "2Sz=8", "2Sz=-3", "2Sz=2\nNSPGaussLeg=1")
            write(input, spin, extra)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        write(input, spin, "2Sz=-2")
        @test parse_expert_mode_files(generate_standard_inputs(input; output_dir=out)).modpara.two_sz == -2
    end
end

@testset "Standard square and triangular lattices" begin
    square = standard_reference("square")
    @test square.modpara.nlocspin == square.modpara.nsite == 16
    @test length(square.exchange_terms) == 32
    @test [t.site2 for t in square.exchange_terms[1:2]] == [1, 4]
    @test square.orbital_idx_matrix[:, 1] == [0, 16, 2, 18, 32, 48, 34, 50,
                                            8, 24, 10, 26, 40, 56, 42, 58]
    @test [t[1] for t in square.qp_trans] == [0, 1, 4, 5]

    triangular = standard_reference("triangular")
    @test triangular.modpara.nsite == 8
    @test length(triangular.transfer_terms) == 80
    @test [t.value for t in triangular.transfer_terms[1:4:9]] == [1, 2, 1]

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = """
            model = HubbardGC
            lattice = triangular
            W = 3
            L = 4
            nelec = 12
            Lsub = 4
            NMPTrans = -4
            phase0 = 180
            t0 = -1.75
            t1 = 1
            t2 = 1.5
            t0' = -1
            t1' = 1.25
            t2' = 0.0625
            t'' = 0.5
            V = -0.25
            V' = 0.125
            V'' = 0.0625
            """
        write(input, base)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.i_flg_orbital_parallel == 1
        @test [t[1] for t in data.qp_trans] == [0, 3, 6, 9]
        @test data.orbital_sgn[2, 1:6] == [-1, 0, 1, -1, 1, 1]
        @test data.orbital_sgn[2, 13:18] == [-1, 1, 1, -1, 1, 1]
        @test last.(standard_rows(joinpath(out, "jastrowidx.def"))[6:16]) ==
              [0, 0, 1, 2, 3, 4, 5, 5, 1, 3, 2]

        # With a two-by-two sublattice the third translation is along L.
        write(input, """
            model=Kondo
            lattice=square
            J=4
            W=4
            L=2
            Wsub=2
            Lsub=2
            t=1
            phase1=180
            nelec=8
            NMPTrans=-4
            """)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.qp_trans[3] == [4:7; 0:3; 12:15; 8:11]
        @test data.qp_trans_sgn[3] == repeat([ones(Int, 4); -ones(Int, 4)], 2)
        @test data.orbital_idx_matrix[[1, 9], [1, 9]] == [0 2; 1 3]
        @test length(data.transfer_terms) == 32  # The two vertical paths cancel.

        for extra in ("t=1", "V1=1", "Wsub=2", "Wsub=0", "phase1=NaN", "J=1")
            write(input, base, extra)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
    end
end

@testset "Standard spin tensors and transverse fields" begin
    spin = standard_reference("spintensor"; mode=:fsz)
    @test isempty(spin.exchange_terms)
    @test length(spin.inter_all_terms) == 48
    @test [t.value for t in spin.transfer_terms[1:4]] ==
          [0.125, -0.125, 0.5 - 0.25im, 0.5 + 0.25im]
    # Directly check the coefficients of Sz S+, S+ Sz, S+ S- and S+ S+.
    @test [t.value for t in spin.inter_all_terms[1:2:7]] ==
          [0.375 - 0.0625im, 0.125 + 0.125im, 0.125 + 0.03125im, 0.375 - 0.09375im]
    for k in 1:2:length(spin.inter_all_terms)
        a, b = spin.inter_all_terms[k], spin.inter_all_terms[k+1]
        @test b.value == conj(a.value)
        @test (b.site0, b.spin0, b.site1, b.spin1, b.site2, b.spin2, b.site3, b.spin3) ==
              (a.site3, a.spin3, a.site2, a.spin2, a.site1, a.spin1, a.site0, a.spin0)
    end

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        # On two sites the reversed bond coincides with the first one.
        # The antisymmetric part of the exchange tensor cancels.
        base = "model=SpinGC\nlattice=chain\nL=2\nJxy=-0.25\nJyx=0.125\nJz=-0.25\n"
        write(input, base)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test [t.value for t in data.inter_all_terms] == [0.0625im, -0.0625im]

        write(input, """
            model=KondoGC
            lattice=square
            W=2
            L=2
            t=1
            nelec=4
            Jx=1
            Jy=-1
            Jz=2
            Gamma=-0.5
            ComplexType=0
            """)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test length(data.inter_all_terms) == 8
        @test all(t -> t.value == 0.5, data.inter_all_terms)
        @test [t.site0 for t in data.inter_all_terms] == [4, 0, 5, 1, 6, 2, 7, 3]

        write(input, "model=HubbardGC\nlattice=chain\nL=4\nt=1\nnelec=4\nGamma_y=-1\n")
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test [t.value for t in data.transfer_terms[1:2]] == [-0.5im, 0.5im]
        for invalid in (base * "ComplexType=0", base * "J0xy=1",
                        "model=Spin\nlattice=chain\nL=4\n2Sz=2\nJx=1\nJy=2",
                        "model=Spin\nlattice=chain\nL=4\n2Sz=0\nJxy=1\nJyx=-1\nComplexType=1")
            write(input, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
    end
end

@testset "Standard honeycomb and kagome lattices" begin
    kitaev = standard_reference("kitaev"; mode=:fsz)
    @test kitaev.modpara.nsite == kitaev.modpara.nlocspin == 12
    @test [t[1] for t in kitaev.qp_trans] == [0, 2, 4, 6, 8, 10]
    @test length(kitaev.inter_all_terms) == 48
    @test [t.value for t in kitaev.inter_all_terms[1:2:7]] == [-0.25, -0.25, -0.25, 0.25]
    @test [t.site1 for t in kitaev.green_one_terms] == [0, 0, 1, 1]
    @test length(kitaev.green_two_terms) == 144

    kagome = standard_reference("kagome")
    @test kagome.modpara.nsite == 12
    @test length(kagome.transfer_terms) == 192
    @test kagome.qp_trans[2] == [6:11; 0:5]
    @test kagome.orbital_idx_matrix[1, :] == [0, 1, 2, 9, 10, 11, 18, 19, 20, 27, 28, 29]
    @test length(kagome.green_one_terms) == 72
    @test length(kagome.green_two_terms) == 216

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = """
            model=KondoGC
            lattice=Honeycomb
            W=2
            L=2
            Wsub=1
            Lsub=2
            NMPTrans=-2
            t=1
            U=4
            phase0=180
            Ncond=6
            J=1
            h=0.25
            Gamma=0.25
            """
        write(input, base)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.modpara.nlocspin == 8
        @test data.qp_trans[2] == [4:7; 0:3; 12:15; 8:11]
        @test unique(t.site1 for t in data.green_one_terms) == [0, 1, 8, 9]
        @test length(data.green_one_terms) == 100
        @test length(data.green_two_terms) == 384
        @test last.(standard_rows(joinpath(out, "geometry.dat"))[8:end]) ==
              [repeat([0, 1], 4); repeat([2, 3], 4)]

        kagome_input = joinpath(@__DIR__, "reference", "mvmc150", "standard", "kagome.in")
        out = mktempdir(dir)
        generate_standard_inputs(kagome_input; output_dir=out)
        @test last.(standard_rows(joinpath(out, "jastrowidx.def"))[6:16]) ==
              [0, 1, 3, 4, 6, 9, 10, 12, 15, 16, 18]
        kagome_gc = replace(base, "Honeycomb"=>"Kagome", "NMPTrans=-2"=>"", "Lsub=2"=>"")
        for extra in ("NMPTrans=-3", "Lsub=3")
            write(input, kagome_gc, extra)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        # StdFace accepts t'' on kagome but emits no third-neighbor bonds.
        plain = mktempdir(dir)
        write(input, kagome_gc)
        generate_standard_inputs(input; output_dir=plain)
        write(input, kagome_gc, "t''=0.5")
        out = mktempdir(dir)
        @test_logs (:warn, r"mVMC 1.5 ignores") generate_standard_inputs(input; output_dir=out)
        compare_standard_files(input, out)
        @test readdir(out) == readdir(plain)
        @test all(f -> read(joinpath(plain, f)) == read(joinpath(out, f)), readdir(out))
    end
end

@testset "Standard supercell vectors" begin
    square = standard_reference("skew")
    @test square.modpara.nsite == 8
    @test square.qp_trans[2] == [2, 4, 5, 6, 3, 7, 1, 0]
    @test square.qp_trans_sgn[2] == [1, 1, 1, 1, 1, 1, -1, -1]
    @test square.orbital_idx_matrix[2, :] == [1, 0, 4, 5, 2, 3, 7, 6]

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        out = mktempdir(dir)
        # A left-handed box with the identity translation in the middle.
        # The last two sublattice components default to the full box.
        base = """
            lattice=Honeycomb
            model=HubbardGC
            a0W=2
            a0L=2
            a1W=1
            a1L=-2
            a0Wsub=1
            a0Lsub=1
            phase0=180
            phase1=180
            NMPTrans=-3
            nelec=12
            t=1
            t'=-0.25
            U=3
            V=0.5
            """
        write(input, base)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.modpara.nsite == 12
        @test [t[1] for t in data.qp_trans] == [4, 0, 8]
        @test [t[1] for t in data.qp_trans_sgn] == [-1, 1, -1]
        @test data.qp_trans[2] == 0:11
        @test standard_rows(joinpath(out, "geometry.dat"))[8:10] ==
              [[0,0,0,0], [0,0,0,1], [-1,1,0,0]]
        @test last.(standard_rows(joinpath(out, "jastrowidx.def"))[6:16]) ==
              [4, 0, 2, 0, 1, 9, 10, 5, 6, 5, 7]

        valid = "model=Spin\nlattice=square\n2Sz=0\nJ=1\n"
        for invalid in ("W=2\nL=3\na0W=2", "W=2\nL=2\nWsub=2\na0Wsub=2",
                        "a0W=2\na0L=1\na1W=4\na1L=2", "W=2\nL=3\na0Wsub=0",
                        "a0W=2\na0L=1\na1W=2\na1L=3\nLsub=2", "a0W=2147483647\na1L=2")
            write(input, valid, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
    end
end

@testset "Standard complex hopping and boundary twists" begin
    chain = standard_reference("hopping"; mode=:cmp)
    hop(t, i, j) = only(x.value for x in t.transfer_terms if
                         (x.site1, x.spin1, x.site2, x.spin2) == (i, 0, j, 0))
    @test hop(chain, 1, 0) == 1 + 0.25im
    @test hop(chain, 0, 1) == 1 - 0.25im
    @test hop(chain, 2, 0) == -0.5im
    @test hop(chain, 0, 5) == -0.25 + im
    @test hop(chain, 5, 0) == -0.25 - im
    @test all(==(1), chain.orbital_sgn)
    @test all(row -> all(==(1), row), chain.qp_trans_sgn)

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        out = mktempdir(dir)
        base = """
            model=Hubbard
            lattice=square
            W=3
            L=4
            nelec=8
            t0=0.25,
            t1=0.5,0.125
            phase0=-180
            phase1=-90
            NMPTrans=-4
            """
        write(input, base, "ComplexType=1")
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test hop(data, 0, 2) == -0.25
        @test hop(data, 0, 9) == 0.125 - 0.5im
        @test hop(data, 9, 0) == conj(hop(data, 0, 9))
        @test data.qp_trans_sgn[2] == repeat([1, 1, -1], 4)
        @test data.qp_trans_sgn[4] == ones(Int, 12)
        write(input, base, "ComplexType=0")
        @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)

        # A third-neighbor hop on two sites can cross the boundary twice.
        short = "model=HubbardGC\nlattice=chain\nL=2\nnelec=2\nphase0=90\n"
        write(input, short, "t''=0.25,0.125")
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test hop(data, 1, 0) == im * (0.25 + 0.125im) - (0.25 - 0.125im)
        for bad in ("1,2,3", ",", "1,NaN", "Inf,1", "1,2i", "1 2")
            write(input, short, "t=$bad")
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
    end
end

@testset "Standard full Green functions" begin
    mktempdir() do dir
        input = joinpath(@__DIR__, "reference", "mvmc150", "standard", "full.in")
        list = generate_standard_inputs(input; output_dir=dir)
        compare_standard_files(input, dir)
        data = parse_expert_mode_files(list)
        @test length(data.green_one_terms) == 16
        @test length(data.green_two_terms) == 256
        out = joinpath(dir, "output")
        job = run_phys_cal_from_namelist(list; mode=:fsz, opt_para=nothing, output_dir=out)
        @test job.status == 0
        one = standard_rows(joinpath(out, "zvo_cisajs_001.dat"))
        two = standard_rows(joinpath(out, "zvo_cisajscktalt_001.dat"))
        # Selected rows from the C v1.5.0 run without a restart.
        @test one[2] ≈ [0, 0, 0, 1, -0.011075954522406206, 0.157734129488494] atol=1e-12
        @test two[31] ≈ [0, 0, 0, 1, 1, 1, 1, 0, -0.01199716893546541, 0.0200852041497128] atol=1e-12
        @test two[61] ≈ [0, 0, 1, 1, 1, 1, 0, 0, 0.35, 0] atol=1e-12
        if haskey(ENV, "MVMC_150_BIN")
            binary = abspath(ENV["MVMC_150_BIN"])
            mktempdir() do ref
                run(pipeline(Cmd(`$binary -s $input`; dir=ref), stdout=devnull))
                for file in ("zvo_cisajs_001.dat", "zvo_cisajscktalt_001.dat")
                    numbers(path) = parse.(Float64, split(read(path, String)))
                    @test numbers(joinpath(out, file)) ≈ numbers(joinpath(ref, "output", file)) rtol=0 atol=1e-12
                end
            end
        end

        input = joinpath(dir, "stan.in")
        for (model, mode, rows) in (("Spin", "raw", 8), ("Kondo", "all", 56))
            write(input, "model=$model\nlattice=chain\nL=2\nJ=1\n2Sz=0\nOutputMode=$mode\n",
                  model == "Spin" ? "" : "nelec=2\nt=1\n")
            out = mktempdir(dir)
            data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
            compare_standard_files(input, out)
            @test length(data.green_one_terms) == rows
            @test length(data.green_two_terms) == rows^2
            pairs = standard_rows(joinpath(out, "greenone.def"))[6:end]
            @test all(t -> t[1] == t[3] || max(t[1], t[3]) >= 2, pairs)
            @test standard_rows(joinpath(out, "greentwo.def"))[6:end] ==
                  [vcat(a, b) for a in pairs for b in pairs]
        end

        for (n, mode) in ((128, "full"), (4, "unknown"))
            write(input, "model=Hubbard\nlattice=chain\nL=$n\nt=1\nnelec=4\nOutputMode=$mode\n")
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=dir)
        end
    end
end

@testset "Standard ladders" begin
    spin = standard_reference("ladder")
    @test spin.modpara.nsite == spin.modpara.nlocspin == 8
    @test length(spin.exchange_terms) == 24
    @test length(spin.green_one_terms) == 4
    @test length(spin.green_two_terms) == 96
    @test length(spin.qp_trans) == 1
    # First leg, second neighbor, rung and both diagonals in C order.
    @test [t.site2 for t in spin.exchange_terms[1:5]] == [2, 4, 1, 3, 7]
    @test [t.value for t in spin.exchange_terms[1:5]] == [-0.5, -0.25, -0.375, 0.0625, -0.25]

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = """
            model=HubbardGC
            lattice=ladder
            W=2
            L=4
            nelec=8
            t0=0.75
            t1=1
            t2=0.25
            t2'=-0.125
            Gamma_y=0.25
            NMPTrans=-4
            phase0=180
            """
        write(input, base)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.qp_trans[2] == [2:7; 0:1]
        @test data.qp_trans_sgn[2] == [1, 1, 1, 1, 1, 1, -1, -1]
        @test length(data.green_one_terms) == 32
        @test [t.value for t in data.transfer_terms[1:2]] == [0.125im, -0.125im]
        @test only(t.value for t in data.transfer_terms
                   if (t.site1, t.spin1, t.site2, t.spin2) == (7, 0, 0, 0)) == 0.125
        geometry = standard_rows(joinpath(out, "geometry.dat"))
        @test geometry[1] == [2, 0, 0]
        @test geometry[8:10] == [[0,0,0,0], [0,0,0,1], [0,1,0,0]]

        # The transverse direction has open ends, including on three legs.
        kondo = replace(base, "HubbardGC" => "KondoGC", "W=2" => "W=3")
        write(input, kondo)
        out = mktempdir(dir)
        data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
        compare_standard_files(input, out)
        @test data.modpara.nlocspin == 12
        @test data.qp_trans[2] == [3:11; 0:2; 15:23; 12:14]
        @test !any(t -> t.site1 == 12 && t.site2 == 14, data.transfer_terms)
        for invalid in (base*"t=1", base*"V=1", base*"phase1=180", base*"Wsub=2",
                        kondo*"J=1", replace(base, "W=2" => "W=0"), replace(base, "W=2" => ""))
            write(input, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
    end
end

@testset "Standard three-dimensional lattices" begin
    kondo = standard_reference("pyrochlore")
    @test kondo.modpara.nsite == 16
    @test kondo.modpara.nlocspin == 8
    @test length(kondo.qp_trans) == 1
    # Each of the four basis sites has its own local spin and Kondo bond.
    @test [(t.site1, t.site2, t.value) for t in kondo.exchange_terms] ==
          [(i+8, i, -0.25) for i in 0:7]
    @test [t.site1 for t in kondo.transfer_terms[1:4]] == [8, 9, 10, 11]

    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        function prepare(text)
            write(input, text)
            out = mktempdir(dir)
            data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
            compare_standard_files(input, out)
            return data, standard_rows(joinpath(out, "geometry.dat"))
        end
        cubic = """
            model=Hubbard
            lattice="Simple Cubic"
            W=2
            L=2
            Height=4
            nelec=16
            t=1
            t'=0.25
            t''=-0.125
            phase2=180
            NMPTrans=-16
            """
        data, geometry = prepare(cubic)
        @test geometry[4] == [0, 0, 180]
        @test data.qp_trans[5] == [4:15; 0:3]
        @test data.qp_trans_sgn[5] == [ones(Int, 12); -ones(Int, 4)]
        # Third-neighbor hopping changes sign across the height boundary.
        hopping = Dict(t.site1 => t.value for t in data.transfer_terms
                       if t.site2 == 0 && t.spin1 == 0 && t.spin2 == 0)
        @test hopping[4] == -hopping[12] == 1
        @test hopping[6] == -hopping[14] == 0.5
        @test hopping[7] == -hopping[15] == -0.5

        fcc = """
            model=Spin
            lattice="Face-Centered Cubic"
            a0W=2
            a1L=2
            a2H=2
            a0H=-1
            a1W=1
            a1H=1
            a0Wsub=1
            a0Hsub=0
            a1Lsub=1
            a1Wsub=0
            a1Hsub=0
            a2Hsub=1
            J0=0.75
            J1=1
            J2=-0.125
            J0'=-0.375
            J1'=0.25
            J2'=0.5
            2Sz=0
            """
        data, geometry = prepare(fcc)
        @test geometry[1:3] == [[0,0.5,0.5], [0.5,0,0.5], [0.5,0.5,0]]
        @test geometry[5:7] == [[2,0,-1], [1,2,1], [0,0,2]]
        @test data.modpara.nsite == 8
        @test length(data.qp_trans) == 1
        @test length(data.exchange_terms) == 28
        @test [t.site2 for t in data.exchange_terms[1:6]] == [1, 2, 6, 3, 7, 5]

        pyro = """
            model=Spin
            lattice=Pyrochlore
            2Sz=0
            J0=1
            J1=0.75
            J2=-0.25
            J0'=0.125
            J1'=0.5
            J2'=-1
            """
        data, geometry = prepare(pyro)
        @test geometry[8:end] == [[0,0,0,i] for i in 0:3]
        @test [t.value for t in data.exchange_terms] == [-1, -0.75, 0.25, -0.125, -0.5, 1]
        for invalid in (cubic*"a0H=1", cubic*"Hsub=3", cubic*"t0''=1", fcc*"J''=1",
                        pyro*"J=1", pyro*"J'=1", replace(cubic, "Height=4"=>"Height=0"))
            write(input, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=mktempdir(dir))
        end
    end
end

include("standard_wannier.jl")
include("wout2geom.jl")

@testset "Standard keyword and value spelling" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = """
            "MODEL" := " Fermion Hubbard ";
            "Lattice" = Square Lattice;
            W = +02;
            L = 4.75;
            ne lec = +08;
            t = -0.5, ,0.125;
            U = + 3.5;
            C Para File Head = " My Params ";
            Complex Type = 1
            Output Mode = " Correlation ";
            NSR Opt Itr Step = 20.0
            NSROptItrSmp=+02
            """
        for model in ("Fermion Hubbard", "Kondo Lattice", "Fermion Hubbard GC")
            write(input, replace(base, "Fermion Hubbard" => model))
            out = mktempdir(dir)
            list = generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            data = parse_expert_mode_files(list)
            @test data.modpara.nsite == (model == "Kondo Lattice" ? 16 : 8)
            @test data.modpara.nsr_opt_itr_step == 20
            @test data.modpara.c_para_file_head == "MyParams"
            @test !isempty(data.green_one_terms)
            @test any(t -> !iszero(imag(t.value)), data.transfer_terms)
        end
        for bad in ("Ncond=10", "CParaFileHead=other", "C Para File Head=other",
                    "U=2", "2Sz=2147483648", "NMPTrans=invalid")
            write(input, base, bad)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=mktempdir(dir))
        end
    end
end

@testset "Standard planar height and sublattice axes" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        base = "model=Hubbard\nlattice=Square\nNcond=4\nt=0.5\nV=0.75\nU=3\nOutputMode=none\n"
        for shape in ("W=2\nL=2\nHeight=2\nHsub=1", "a0W=2\na1L=2\na2H=2\na2Hsub=1")
            out = mktempdir(dir)
            write(input, base, shape)
            list = @test_logs (:warn, r"bonds at height zero") generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            data = parse_expert_mode_files(list)
            @test data.modpara.nsite == 8
            @test length(data.coulomb_intra_terms) == 8
            @test length(data.transfer_terms) == 16
            @test all(t -> max(t.site1, t.site2) < 4 && t.value == 2, data.transfer_terms)
            @test standard_rows(joinpath(out, "coulombinter.def"))[6] == [0, 1, 3.0]
            @test standard_rows(joinpath(out, "geometry.dat"))[end] == [1, 1, 1, 0]
        end
        for lattice in ("Chain", "Ladder")
            spec = "model=Hubbard\nlattice=$lattice\nL=4\nNcond=4\n" * (lattice=="Ladder" ? "W=2\n" : "")
            write(input, spec, "Height=1\nHsub=1\nOutputMode=none")
            out = mktempdir(dir)
            generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            @test standard_rows(joinpath(out, "qptransidx.def"))[2][2] == 1
            write(input, spec, "Height=2")
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=out)
        end
        for invalid in ("W=2\nL=2\nHeight=2\nHsub=3", "a0W=2\na1L=2\na2H=2\na2W=2",
                        "W=2\nL=2\na0H=1", "L=2\nHeight=0")
            write(input, base, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=dir)
        end
    end
end

@testset "Standalone Standard generator" begin
    cmd = MVMCExpertModeParsers.StandardMode.vmcdry
    mktempdir() do dir
        out = joinpath(dir, "inputs")
        io = IOBuffer()
        @test cmd(String[]; io, program="vmcdry.jl", output_dir=out) == 1
        @test String(take!(io)) == "Usage: vmcdry.jl StdFace.def\n"
        for flag in ("-v", "--version")
            @test cmd([flag]; io, output_dir=out) == 0
            @test startswith(String(take!(io)), "Julia-mVMC version 1.5.0 (")
        end
        @test !ispath(out)
        input = joinpath(dir, "stan.in")
        for (model, terms) in (("Spin", "2Sz=0\nJx=1"), ("Hubbard", "Ncond=4\nGamma_y=0.25"))
            write(input, "Lattice=Chain\nL=4\nModel=$model\nComplexType=0\n$terms\n")
            target = mktempdir(dir)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=target)
            @test isempty(readdir(target))
            @test cmd([input, "extra"]; output_dir=target) == 0
            compare_standard_files(input, target)
            list = joinpath(target, "namelist.def")
            if model == "Spin"
                @test isfile(joinpath(target, "interall.def"))
                @test_throws "spin-changing InterAll" parse_expert_mode_files(list)
            else
                data = parse_expert_mode_files(list)
                @test any(t -> !isreal(t.value), data.transfer_terms)
                @test_throws "complex coefficient" MVMCOptimizers.validate_supported_para_opt_data(data)
            end
        end
    end
end

@testset "Unused Standard settings in mVMC 1.5" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        for (lattice, model, active, ignored) in (
            ("Chain", "Spin", "J=1", "t0'=0.25\nJ2''xy=3"),
            ("Ladder", "Kondo", "t1=1", "V0'=0.25\nJ0'x=2"),
            ("Square", "Hubbard", "t=1", "J1'yz=3\nt2''=0.5,0.25"),
            ("Triangular", "Kondo", "t=1\nJ=2", "J''=3"),
            ("Honeycomb", "Spin", "J=1", "t''=0.5\nV0''=3"),
            ("Kagome", "Spin", "J=1", "J2''=3\nt''=0.5"),
            ("Cubic", "Hubbard", "t=1", "cutoff_t_a0H=0.25"),
        )
            base = "model=$model\nlattice=$lattice\nL=4\n2Sz=0\nOutputMode=none\n$active\n"
            lattice == "Chain" || (base *= "W=2\n")
            model == "Spin" || (base *= "Ncond=4\n")
            out, plain = mktempdir(dir), mktempdir(dir)
            write(input, base)
            generate_standard_inputs(input; output_dir=plain)
            extras = lattice == "Cubic" ? "" : "phase2=180\nWz=2\n"
            write(input, base, extras, ignored, "\ncutoff_j=0.4\nlambda_u=1.5\n")
            @test_logs (:warn, r"mVMC 1.5 ignores") generate_standard_inputs(input; output_dir=out)
            compare_standard_files(input, out)
            @test readdir(out) == readdir(plain)
            @test all(f -> read(joinpath(plain, f)) == read(joinpath(out, f)), readdir(out))
        end
        base = "model=Hubbard\nlattice=Square\nW=2\nL=2\nNcond=4\nt=1\n"
        for invalid in ("V2=1", "J1'xx=1", "cutoff_v=1", "phase2=bad", "t2''=1,2,3",
                        "t0=2", "J0=1", "t3''=1", "Wz=Inf")
            write(input, base, invalid)
            @test_throws ArgumentError generate_standard_inputs(input; output_dir=mktempdir(dir))
        end
    end
end

@testset "Standard transverse fields on itinerant and local spins" begin
    mktempdir() do dir
        input = joinpath(dir, "stan.in")
        for model in ("HubbardGC", "KondoGC", "SpinGC")
            spec = "model=$model\nlattice=Chain\nL=4\nOutputMode=none\nGamma=0.25\n"
            model == "SpinGC" || (spec *= "Ncond=4\n")
            for y in (1e-12, -2e-12, 3e-12)
                write(input, spec, "ComplexType=1\nGamma_y=$y\n")
                out = mktempdir(dir)
                data = parse_expert_mode_files(generate_standard_inputs(input; output_dir=out))
                compare_standard_files(input, out)
                @test !isempty(data.transfer_terms)
                for t in data.transfer_terms
                    local_spin = model == "SpinGC" || (model == "KondoGC" && t.site1 < 4)
                    value = local_spin || abs(y) >= 2e-12 ? y/2 : 0.0
                    @test real(t.value) == 0.125
                    @test abs(imag(t.value)) ≈ abs(value) rtol=1e-14
                end
            end
            out = mktempdir(dir)
            write(input, spec, "ComplexType=0\nGamma_y=1e-12\n")
            if model == "HubbardGC"
                generate_standard_inputs(input; output_dir=out)
                compare_standard_files(input, out)
                write(input, spec, "ComplexType=0\nGamma_y=2e-12\n")
            end
            @test_throws "Complex interactions" generate_standard_inputs(input; output_dir=out)
        end
    end
end
