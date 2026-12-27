using Test
using MVMCOptimizers

@testset "greenr2k boundary phases and structure factors" begin
    mktempdir() do dir
        out = mkpath(joinpath(dir, "nested", "result"))
        list = joinpath(dir, "namelist.def")
        geometry = joinpath(dir, "geometry.dat")
        write(list, "ModPara ./modpara.def\nOneBodyG 'one''s file.def'\nTwoBodyG two.def\n")
        write(joinpath(dir, "modpara.def"),
              "CDataFileHead xyz\nNsite 4\nNDataIdxStart 3\nNDataQtySmp 2\nOutputDir nested/result\n")
        # The origin is not site zero. A single occupied spin sublattice
        # alternates in each member of an equal mixture of two Néel states.
        positions = [3,0,1,2]
        one = Dict{NTuple{4,Int},Float64}()
        two = Dict{NTuple{8,Int},Float64}()
        for (j, r) in zip(0:3, positions), s in 0:1
            one[1,s,j,s] = r == 0 ? 0.5 : 0.0
            for t in 0:1
                n = r%2 == xor(s,t) ? 0.5 : 0.0
                two[1,s,1,s,j,t,j,t] = n
                s != t && (two[1,s,j,s,j,t,1,t] = 0.0)
            end
        end
        for (table, name, key, suffix) in ((one,"one's file","NCisAjs","cisajs"),
                                            (two,"two","NCisAjsCktAltDC","cisajscktalt"))
            ids = collect(keys(table))
            rows = [join(id, " ") for id in ids]
            write(joinpath(dir, name * ".def"), "===\n$key $(length(rows))\n===\n===\n===\n",
                  join(rows, "\n"), "\n")
            for (sample, probe) in ((3,0.0),(4,0.25))
                one[1,0,0,0] = probe
                open(joinpath(out, "xyz_$(suffix)_00$sample.dat"), "w") do io
                    for (id, row) in zip(ids, rows)
                        println(io, row, " ", table[id], " 0")
                    end
                end
            end
        end
        rows(file) = [parse.(Float64, split(line)) for line in eachline(file)
                      if !isempty(strip(line)) && !startswith(strip(line), "#")]
        for angle in (0,70,180)
            write(geometry, "1 0 0\n0 1 0\n0 0 1\n0 $angle 0\n1 0 0\n0 4 0\n0 0 1\n",
                  join(("0 $r 0 0" for r in positions), "\n"), "\n2 2\nG 0 0 0\nY 0 0.5 0\n1 4 1\n")
            file = only(greenr2k(list, geometry))
            @test file == joinpath(out, "xyz_corr.dat")
            @test isfile(joinpath(dir, "kpath.gp"))
            @test length(rows(joinpath(out, "xyz_corr_004.dat.frmsf"))) == 14
            actual = rows(file)
            @test length(actual) == 3
            for (i,row) in enumerate(actual)
                k = (i-1)*π/2
                up = 0.125cis(k-deg2rad(angle))
                sz = i == 3 ? 0.25 : 0.0
                @test length(row) == 25
                @test row[1] ≈ k/(2π)
                @test complex.(row[2:2:12], row[3:2:13]) ≈
                    [0.5+up, 0.5, 0.0, sz, 0.125, sz+0.125] atol=1e-12
                @test row[14:15] ≈ abs.([real(up),imag(up)]) atol=1e-12
                @test all(iszero, row[16:end])
            end
            if haskey(ENV, "MVMC_GREENR2K_BIN")
                cd(dir) do
                    run(pipeline(`$(ENV["MVMC_GREENR2K_BIN"]) namelist.def geometry.dat`; stdout=devnull))
                end
                for (native, ref) in zip(actual, rows(file))
                    @test native ≈ ref atol=1e-5
                end
            end
        end
        write(joinpath(dir, "two.def"), "===\nNCisAjsCktAltDC 0\n===\n===\n===\n")
        @test_throws ErrorException greenr2k(list, geometry)
    end
end

@testset "greenr2k list-directed records and multi-orbital batches" begin
    G = MVMCOptimizers.GreenR2K
    @test G.read_fields(IOBuffer("1000000*1\n"), 2) == ["1", "1"]
    @test G.read_fields(IOBuffer("'K'' point' 2*0\n1\n"), 4) == ["'K'' point'", "0", "0", "1"]
    for text in ("0*1", "3*", "1,2/", "1\n2", "'unfinished 0 1")
        @test_throws ErrorException G.read_fields(IOBuffer(text), 3)
    end
    @test_throws ArgumentError G.real_field("1-2-3")
    cases = (
        (0, [".dat"], [".dat"]),
        (1, ["_set$(i)step$k.dat" for k in (0,2) for i in 0:1], ["_step0.dat", "_step2.dat"]),
        (2, ["_eigen0.dat", "_eigen1.dat"], ["_eigen0.dat", "_eigen1.dat"]),
        (3, ["_eigen0.dat", "_eigen1.dat"], ["_eigen0.dat", "_eigen1.dat"]),
        (4, ["_007.dat", "_008.dat"], [".dat"]),
    )
    for (mode, samples, outputs) in cases
        mktempdir() do dir
            out = mkpath(joinpath(dir, "output"))
            list, geom = joinpath(dir, "namelist.def"), joinpath(dir, "geometry.dat")
            write(list, "ModPara p.def\nOneBodyG one.def\nTwoBodyG two.def\nCalcMod m.def\n")
            count_key = mode == 4 ? "NumAve" : "NDataQtySmp"
            write(joinpath(dir, "p.def"),
                  "CDataFileHead zvo\nNsite, 2\nNDataIdxStart 7/\n$count_key 2\n",
                  "Lanczos_max 1*3\nExpecInterval\n2\n'exct' 2\n")
            write(joinpath(dir, "m.def"), "CalcType,\n$mode\n")
            write(joinpath(out, "CHECK_Memory.dat"), "MAX DIMENSION idim_max=2\n")
            write(geom, """
                1.0D+00, 2*0
                0, 1, 0
                0 0
                1
                3*0

                1, 0, 0
                0, 1, 0
                0, 0, 1
                3*0, 0
                3*0, 1
                2 1
                "K point" 3*0.0
                1X* 5.0-001 2*0
                2, 1, 1/
                """)
            one = [(i,s,j,s) for i in 0:1 for j in 0:1 for s in 0:1]
            two = [(i,s,i,s,j,t,j,t) for (i,s,j,_) in one for t in 0:1]
            for (i,s,j,_) in one
                push!(two, mode == 4 ? (i,s,j,s,j,1-s,i,1-s) : (i,s,i,1-s,j,1-s,j,s))
            end
            for (table, file, suffix) in ((one,"one","cisajs"), (unique(two),"two","cisajscktalt"))
                rows = [join(t, ",") for t in table]
                write(joinpath(dir, "$file.def"), "*****\nNCis, $(length(rows))\n===\n===\n===\n",
                      join(rows, " unused\n\n"), "\n")
                for (i, tail) in enumerate(samples)
                    open(joinpath(out, "zvo_$(suffix)$tail"), "w") do io
                        for (j, row) in enumerate(rows)
                            println(io, row, ",\n", i*j, "d-2, 0.0\n")
                        end
                    end
                end
            end
            paths = greenr2k(list, geom)
            @test paths == [joinpath(out, "zvo_corr$name") for name in outputs]
            @test occursin("'K point'", readline(joinpath(dir, "kpath.gp")))
            @test occursin("'1X*'", readline(joinpath(dir, "kpath.gp")))
            data(path) = [parse.(Float64, split(line)) for line in eachline(path)
                          if !startswith(strip(line), "#") && !isempty(strip(line))]
            actual = data.(paths)
            for rows in actual
                @test length(rows) == 2
                @test last(rows)[1] ≈ 0.5
                @test length(first(rows)) == (mode in (1,4) ? 97 : 49)
            end
            @test first(first(actual))[2] ≈ (mode in (1,4) ? 0.015 : 0.01)
            grids = [joinpath(out, "zvo_corr$tail.frmsf") for tail in samples]
            native = data.(grids)
            @test all(rows -> rows[3] == [2] && length(rows) == 14, native)
            if haskey(ENV, "MVMC_GREENR2K_BIN")
                bin = abspath(ENV["MVMC_GREENR2K_BIN"])
                run(pipeline(Cmd(`$bin namelist.def geometry.dat`; dir=dir), stdout=devnull))
                for (rows, file) in zip([actual; native], [paths; grids])
                    expected = data(file)
                    @test length(rows) == length(expected)
                    for (x, y) in zip(rows, expected)
                        @test x ≈ y atol=1e-6 rtol=5.1e-5
                    end
                end
            end
        end
    end
end
