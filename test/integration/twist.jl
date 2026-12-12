using Test
using MVMCExpertModeParsers
using MVMCOptimizers

@testset "mVMC 1.5.0 Twist" begin
    ref = joinpath(@__DIR__, "reference")
    for case in (:real, :cmp, :fsz, :fsz_fixed, :gc)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            mode = case in (:gc, :fsz_fixed) ? :fsz : case
            folder = case == :gc ? joinpath("mvmc150", "gc", "APBC_chain") : "hubbard_chain_$mode"
            cp(joinpath(ref, folder, "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            write(params, replace(
                read(params, String),
                r"NVMCCalMode +\d+" => "NVMCCalMode 1",
                r"NVMCSample +\d+" => "NVMCSample 100",
            ))
            if case == :fsz_fixed
                open(params, "a") do io
                    println(io, "2Sz 0")
                end
            end
            n = case == :gc ? 4 : 6
            lattice = joinpath(input, "lattice.def")
            twist = joinpath(input, "twist.def")
            open(lattice, "w") do io
                println(io, "-----\nNLattice $(n÷2) 2 1 1\n-----\nsite x y z orb\n-----")
                for i in n-1:-1:0
                    println(io, "$i $(i÷2) $(i%2) 0 0")
                end
            end
            open(twist, "w") do io
                println(io, "-----\nNTwist 2\n-----\nt site spin Wx Wy Wz\n-----")
                for i in 0:n-1, s in 1:-1:0, t in 0:1
                    println(io, "$t $i $s $(0.11*(t+s)) 0.17 0.23")
                end
            end
            open(list, "a") do io
                println(io, "Twist twist.def\nLattice lattice.def")
            end
            opt_para = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "native")
            file = "zvo_twist_001.dat"
            oracle = joinpath(ref, "mvmc150", "twist", "$case.dat")
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para)
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            numbers(path) = parse.(Float64, split(read(path, String)))
            expected = numbers(oracle)
            @test length(expected) == 8
            @test numbers(joinpath(output_dir, file)) ≈ expected atol=1e-10 rtol=0
            if external
                @test numbers(joinpath(input, "output", file)) ≈ expected atol=1e-10 rtol=0
            end
        end
    end
end

@testset "Twist and Lattice validation" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "hubbard_chain_real", "inputs"), input)
        list = joinpath(input, "namelist.def")
        lattice = joinpath(input, "lattice.def")
        twist = joinpath(input, "twist.def")
        parse_data() = MVMCExpertModeParsers.parse_expert_mode_files(list)
        open(list, "a") do io
            println(io, "twist twist.def")
        end
        @test_throws "Required Twist" parse_data()
        header = "-----\nNTwist 0\n-----\nt site spin Wx Wy Wz\n-----\n"
        write(twist, header)
        @test isempty(parse_data().twist)
        rows = join(["0 $i $s 0.1 0.2 0.3\n" for i in 0:5 for s in 0:1])
        valid = replace(header, "NTwist 0" => "NTwist 1") * rows
        write(twist, valid)
        @test_throws "Twist requires Lattice" parse_data()
        open(list, "a") do io
            println(io, "LATTICE lattice.def")
        end
        @test_throws "Required Lattice" parse_data()
        sites = "-----\nNLattice 1 1 3 2\n-----\nsite x y z orb\n-----\n" *
                join(["$i 0 0 $(i÷2) $(i%2)\n" for i in 0:5])
        for invalid in ("6 0 0 0 0", "1 0 0 0 0", "0 0 0 3 0", "0 0 0 0 2", "0 0 0")
            write(lattice, replace(sites, "0 0 0 0 0" => invalid))
            @test_throws "required Lattice" parse_data()
        end
        write(lattice, replace(sites, "1 1 3 2" => "1 1 0 2"))
        @test_throws "positive" parse_data()
        write(lattice, replace(sites, "1 1 3 2" => "1 1 4 2"))
        @test_logs (:warn, r"Lattice dimensions") parse_data()
        write(lattice, sites)
        data = parse_data()
        @test data.twist[11, 1] == (6, 0.6)
        @test data.twist[12, 1] == (12, 0.6)
        for invalid in ("1 0 0 0.1", "0 6 0 0.1", "0 0 2 0.1", "0 0 1 0.1", "0 0 0 NaN", "0 0 0")
            write(twist, replace(valid, "0 0 0 0.1" => invalid))
            @test_throws "required Twist" parse_data()
        end
        for count in (-1, 0, 2)
            write(twist, replace(valid, "NTwist 1" => "NTwist $count"))
            @test_throws "required Twist" parse_data()
        end
    end
end
