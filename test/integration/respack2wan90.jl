using Test
using MVMCExpertModeParsers

include(joinpath(@__DIR__, "..", "..", "tool", "respack2wan90.jl"))

@testset "RESPACK to Wannier90 conversion" begin
    mktempdir() do dir
        for sub in ("dir-wfn", "dir-wan", "dir-intW", "dir-intJ")
            mkdir(joinpath(dir, sub))
        end
        write(joinpath(dir, "dir-wfn/dat.lattice"), "2 1 0\n0 3 0\n0 0 1\n")
        write(joinpath(dir, "dir-wan/dat.wan-center"), "header\nheader\n0 0 0\n1 2 0")
        matrices = (("dir-wan/dat.h_mat_r", "hr"), ("dir-intW/dat.Wmat", "ur"),
                    ("dir-intJ/dat.Jmat", "jr"))
        header = "header\nheader\nheader\n"
        for ending in ("\n\n", "\n", "", "\n \t\n\n")
            for (scale, (source, _)) in enumerate(matrices)
                text = IOBuffer()
                print(text, header)
                for x in 0:1
                    x == 1 && print(text, "\n\n \t\n")
                    print(text, "$x -1 0")
                    for i in 2:-1:1, j in 1:2
                        print(text, "\n$i $j ", scale*(100x+10i+j), " ", scale*(i-j))
                    end
                end
                write(joinpath(dir, source), take!(text), ending)
            end
            Respack2Wan90.respack2wan90(; dir)
            for (scale, (_, suffix)) in enumerate(matrices)
                lines = readlines(joinpath(dir, "zvo_$suffix.dat"))
                @test lines[1:4] == ["Converted from RESPACK", "2", "2", "    1    1"]
                @test length(lines) == 12
                for x in 0:1, j in 1:2, i in 1:2
                    row = parse.(Float64, split(lines[4+4x+2(j-1)+i]))
                    @test row == [x, -1, 0, i, j, scale*(100x+10i+j), scale*(i-j)]
                end
            end
            geom = readlines(joinpath(dir, "zvo_geom.dat"))
            @test geom[4] == "2"
            @test parse.(Float64, split(geom[1])) ≈ 0.529177249 .* [2,1,0] atol=1e-6
            @test parse.(Float64, split(geom[6])) ≈ [0.5,0.5,0.0]
        end

        # Use the converter output directly as Standard-mode matrix inputs.
        standard = joinpath(dir, "stan.in")
        write(standard, """
            model = Hubbard
            lattice = Wannier90
            W = 3
            L = 3
            nelec = 18
            ComplexType = 1
            cutoff_length_u = 0
            cutoff_length_j = 0
            """)
        list = generate_standard_inputs(standard; output_dir=dir)
        data = parse_expert_mode_files(list)
        @test data.modpara.nsite == 18
        @test only(t.value for t in data.transfer_terms
                   if (t.site1, t.spin1, t.site2, t.spin2) == (0,0,13,0)) == -12 + im
        @test data.coulomb_inter_terms[2].value == 24
        @test data.hund_terms[2].value == 36
        @test data.pair_hop_terms[3].value == 36

        input, output = joinpath(dir,"source"), joinpath(dir,"result")
        for n in (15,16)
            write(input, header, join(("$i 0 0\n1 1 1 0" for i in 1:n), "\n\n"))
            Respack2Wan90.res2wan(input, output)
            rows = readlines(output)
            @test rows[4] == "    1"^15
            @test length(rows) == 3 + cld(n,15) + n
        end
        for invalid in ("\n\n", "0 0 0\n1 1 1 0\n1 2 2 0", "0 0 0\n2 1 1 0",
                        "0 0 0\n" * "1 1 1 0\n"^4)
            write(input, header, invalid)
            @test_throws ErrorException Respack2Wan90.res2wan(input, output)
        end
    end
end
