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
