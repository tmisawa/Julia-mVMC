using Test
include(joinpath(@__DIR__, "..", "..", "tool", "gen_frmsf.jl"))

@testset "Legacy FermiSurfer channel grids" begin
    mktempdir() do dir
        path = joinpath(dir, "spin mesh.dat")
        headers = repeat("# header\n", 4)
        # Grid dimensions 2, 3 and 4. The first index varies fastest.
        rows = String[]
        for k in 0:3, j in 0:2, i in 0:1
            index = length(rows)+1
            point = (i/2 + k/4, j/3, -k/2)
            values = ("$(index).001", 0, "-$(index).125", 0, "$(index)e-4", 0,
                      101, 0, 102, 0, "$(index).000000000001", 0)
            push!(rows, join((point..., values...), "  "))
        end
        body = join(rows, "\n")
        write(path, headers, body)
        files = GenFrmsf.gen_frmsf(path, 2, 3, 4)
        @test files == [path * ".$tag.frmsf" for tag in ("up", "down", "density", "s2")]
        for (file, column) in zip(files, (4, 6, 8, 14))
            lines = readlines(file)
            @test lines[1:6] == ["4 3 2", "1", "1", "1 0 -2", "0 1 0", "1 0 0"]
            block = [split(row)[column] for row in rows]
            @test lines[7:end] == vcat(block, block)
        end
        @test GenFrmsf.axis_value(1/3) == "0.333333"
        @test GenFrmsf.axis_value(-0.0) == "0"
        original = read.(files)
        for dims in ((0, 3, 4), (2, -3, 4), (1, 3, 4), (typemax(Int), 2, 2))
            @test_throws ArgumentError GenFrmsf.gen_frmsf(path, dims...)
        end
        for text in (headers * join(rows[1:end-1], "\n"), headers * body * "\n" * rows[1],
                     headers * "1 2 3\n" * body, headers * replace(body, "1.001"=>"NaN"),
                     "# k-length[1]\n" * headers * body)
            write(path, text)
            @test_throws ArgumentError GenFrmsf.gen_frmsf(path, 2, 3, 4)
            @test read.(files) == original
        end
    end
end
