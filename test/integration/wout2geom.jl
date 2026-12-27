include(joinpath(@__DIR__, "..", "..", "tool", "wout2geom.jl"))

@testset "Wannier90 final centres to Standard geometry" begin
    mktempdir() do dir
        source = joinpath(dir, "sample.wout")
        geometry = joinpath(dir, "zvo_geom.dat")
        sample = """
            Lattice Vectors (Bohr)
              a_1  2.000000  0  0
              a_2  1.000000  2  0
              a_3  0.000000  0  2
            Reciprocal-Space Vectors (Bohr^-1)
              b_1  3.141592653589793D+00 -1.5707963267948966 0
              b_2  0 3.141592653589793 0
              b_3  0 -0.000000 3.141592653589793
            |  Number of Wannier Functions     :     2   |
            Initial State
              WF centre and spread    1  ( 0.0, 0.0, 0.0 ) 1.0
            Final State
              WF centre and spread    1  ( 1.0, 1.0,-0.0 ) 1.0
              WF centre and spread    2  ( 2.0,-12.0, 1.0 ) 2.0
            """
        write(source, chomp(sample))
        Wout2Geom.wout2geom(source, geometry)
        expected = [
            "2.000000 0.000000 0.000000",
            "1.000000 2.000000 0.000000",
            "0.000000 0.000000 2.000000",
            "2",
            "0.250000 0.500000 0.000000",
            "4.000000 -6.000000 0.500000",
        ]
        @test readlines(geometry) == expected
        buffer = IOBuffer()
        Wout2Geom.wout2geom(source, buffer; indexed=true)
        @test readlines(seekstart(buffer)) ==
              [expected[1:4]; "0 "*expected[5]; "1 "*expected[6]]
        @test_throws ArgumentError Wout2Geom.wout2geom(source, source)
        @test read(source, String) == chomp(sample)

        # Supply the new geometry to both Standard generators.
        write(joinpath(dir, "zvo_hr.dat"), """
            Onsite and interorbital terms
            2
            1
            1
            0 0 0 1 1 0 0
            0 0 0 2 1 1 0
            0 0 0 1 2 1 0
            0 0 0 2 2 0 0
            """)
        input = joinpath(dir, "stan.in")
        write(input, "model=Hubbard\nlattice=Wannier90\nW=2\nnelec=4\nOutputMode=none\n")
        out = mktempdir(dir)
        list = generate_standard_inputs(input; output_dir=out)
        @test parse_expert_mode_files(list).modpara.nsite == 4
        compare_standard_files(input, out)

        # Parsing a broken restart must leave an existing geometry intact.
        for invalid in (
            replace(sample, "b_3"=>"b_4"),
            replace(sample, "1.000000"=>"Inf"),
            replace(sample, "Functions"=>"Centres"),
            replace(sample, ":     2"=>":     0"),
            replace(sample, "Final State"=>"Iteration"),
            replace(sample, "spread    2"=>"spread    1"),
            replace(sample, "-12.0"=>"NaN"),
            sample * " Final State\n",
        )
            write(source, invalid)
            @test_throws ArgumentError Wout2Geom.wout2geom(source, geometry)
            @test readlines(geometry) == expected
        end
    end
end
