using MVMCOptimizers, Test
isdefined(@__MODULE__, :prepare_lanczos2) || include("lanczos2_inputs.jl")

@testset "Stabilized Lanczos samples per chain and pooled blocks" begin
    layout = MVMCOptimizers.power_sample_layout
    for independent in (false, true)
        @test_throws ArgumentError layout(4, 2, independent)
        @test_throws ArgumentError layout(9, 1, independent)
        @test layout(8, 1, independent) == (8, 4)
        @test layout(15, 2, independent) == (30, 15)
        @test layout(64, 3, independent) == (192, 16)
    end
    @test_throws ArgumentError layout(9, 2, false)
    @test layout(9, 2, true) == (18, 9)
    @test_throws ArgumentError layout(17, 2, true)
end

function prepare_stabilized_input(dir, name, step; independent=false)
    files = prepare_lanczos2(dir, name)
    para = joinpath(files.input, "modpara.def")
    write(para, replace(read(para, String),
        "NLanczosStep 2"=>"NLanczosStep $step\nNLanczosEstimatorMode 1"))
    if independent
        ref = joinpath(@__DIR__, "reference", "mvmc150", "stabilized")
        for file in ("interall.def", "lsinterall.def")
            cp(joinpath(ref, file), joinpath(files.input, file))
        end
        write(files.list,
              replace(read(files.list, String), r"(?m)^ *CoulombIntra.*\n"=>""),
              "InterAll interall.def\n")
    end
    return files
end

@testset "Stabilized canonical Power-Lanczos" begin
    for name in (
            "hubbard_chain_real",
            "hubbard_chain_cmp",
            "heisenberg_chain_real",
            "heisenberg_chain_cmp",
            "hubbard_projected",
        ),
        step = 1:2

        mktempdir() do dir
            (; list, input, opt_para, mode)=prepare_stabilized_input(dir, name, step)
            output_dir=joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                push!(outputs, joinpath(input, "output"))
            end
            expected=readlines(
                joinpath(@__DIR__, "reference", "mvmc150", "stabilized", "$name$step.dat"),
            )
            numbers(s) = parse.(Float64, split(s))
            for out in outputs
                lines=readlines(joinpath(out, "zvo_pl_out_001.dat"))
                @test lines[1:2]==expected[1:2]
                @test all(
                    isapprox.(
                        numbers(lines[3]),
                        numbers(expected[3]);
                        atol = 1e-8,
                        rtol = 1e-9,
                    ),
                )
            end
        end
    end
end

@testset "Fixed-number Lanczos with large projection exponents" begin
    for (name, step, independent, indices, value, energy, variance) in (
        ("hubbard_chain_real", 1, false, 7:3:12, 1100, 5.354840479724983, 0.14973827583940036),
        ("hubbard_chain_cmp", 2, false, 7:3:12, -1100, -3.2059705199171855, 0.13202125181017976),
        ("hubbard_projected", 2, false, 13:3:27, -1100, 0.8974142452301564, 7.843638612958624),
        ("hubbard_chain_real", 1, true, 13:3:27, -800, 5.393684249998882, 0.4646544625878981),
    )
        mktempdir() do dir
            files = prepare_stabilized_input(dir, name, step; independent)
            (; list, input, mode) = files
            if independent
                open(list, "a") do io
                    println(io, "LsInterAll lsinterall.def\nLsTrans trans.def")
                end
            end
            # The Hubbard restart begins with two Gutzwiller and five
            # Jastrow parameters after the six energy/variance entries.
            v = parse.(Float64, split(read(files.opt_para, String)))
            v[indices] .= value
            opt_para = joinpath(input, "initial.def")
            write(opt_para, join(v, ' '), "\n")
            output_dir = joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            result(out) = parse.(Float64, split(last(readlines(joinpath(out, "zvo_pl_out_001.dat")))))
            row = result(output_dir)
            @test all(isfinite, row)
            @test row[1] ≈ energy atol=1e-8
            @test row[3] ≈ variance atol=1e-8
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                expected = result(joinpath(input, "output"))
                @test all(isapprox.(row, expected; atol=1e-8, rtol=1e-8))
            end
        end
    end
end

@testset "Lanczos guide weights across orbital scales" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "PLFirstLanczos", "inputs"), input)
        list = joinpath(input, "namelist.def")
        # Momentum π removes the empty and full sectors. With diagonal
        # transfer only, every populated state has N=2 and E=-N/4.
        write(list, join(filter(!contains("CoulombIntra"), readlines(list)), '\n'), "\n")
        trans = joinpath(input, "trans.def")
        rows = readlines(trans)
        rows[2] = "NTransfer 4"
        write(trans, join([rows[1:5]; rows[end-3:end]], '\n'), "\n")
        qp = joinpath(input, "qptransidx.def")
        header = readlines(qp)[1:5]
        header[2] = "NQPTrans 2"
        write(qp, join(header, '\n'), "\n0 1 0\n1 -1 0\n0 0 0 1\n0 1 1 1\n1 0 1 1\n1 1 0 1\n")
        open(joinpath(input, "modpara.def"), "a") do io
            println(io, "\nNMPTrans 2\nNVMCSample 14\nRndSeed 101\nNDataIdxStart 7")
        end
        opt_para = joinpath(input, "initial.def")
        initial = parse.(Float64, split(read(opt_para, String)))
        results(path) = parse.(Float64, split(last(readlines(joinpath(path, "zvo_pl_out_007.dat")))))
        for scale in (1e-300, 1e-160, 1e160, 1e300)
            values = copy(initial)
            values[7:end] .*= scale
            write(opt_para, join(values, ' '), "\n")
            output_dir = joinpath(dir, "native$scale")
            run_phys_cal_from_namelist(list; mode=:cmp, opt_para, output_dir)
            row = results(output_dir)
            @test all(isfinite, row)
            @test row[1:6] ≈ [-0.5, 0, 0, 0, 0, 0] atol=1e-11
            @test row[9] == 1
            number = readlines(joinpath(output_dir, "zvo_gc_pl_number_007.dat"))
            @test "hist 2 14" in number
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                # Autocorrelation of a constant energy depends on roundoff.
                ref = results(joinpath(input, "output"))
                @test row[1:6] ≈ ref[1:6] atol=1e-11
                @test row[9:end] ≈ ref[9:end] atol=1e-11
            end
        end
    end
end

@testset "Grand canonical Lanczos beyond the range of raw amplitudes" begin
    # N=4 makes the orbital scaling quadratic. APBC also exercises
    # projection exponents whose exponentials cannot be stored as doubles.
    for (name, change, energy, variance, hist4) in (
        ("FirstLanczos", :large, 2.0, 0.0, 128),
        ("FiniteSpin", :small, -2.6514183722678175, 0.2552490502757925, 128),
        ("APBC", :jastrow, -5.109941683914726, 3.2402845844713184, 128),
        ("APBC", :gutz, -7.329533152709879, 4.034576249027346, 82),
    )
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "PL$name", "inputs"), input)
            list = joinpath(input, "namelist.def")
            open(joinpath(input, "modpara.def"), "a") do io
                println(io, "\nNVMCWarmUp 32\nNVMCSample 128")
            end
            opt_para = joinpath(input, "initial.def")
            v = parse.(Float64, split(read(opt_para, String)))
            if change == :jastrow
                v[19:3:36] .= -1100
            elseif change == :gutz
                v[7] = -1100
            else
                v[7:end] .*= (change == :large ? 1e300 : 1e-300)
            end
            write(opt_para, join(v, ' '), "\n")
            mode = name == "APBC" ? :fsz : :cmp
            output_dir = joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            numbers(out) = readlines(joinpath(out, "zvo_gc_pl_number_001.dat"))
            result(out) = parse.(Float64, split(last(readlines(joinpath(out, "zvo_pl_out_001.dat")))))
            row = result(output_dir)
            @test all(isfinite, row)
            @test row[1] ≈ energy atol=1e-9
            @test row[3] ≈ variance atol=1e-9
            @test "hist 4 $hist4" in numbers(output_dir)
            key = change in (:small, :gutz) ? "MVMC_150_REFINED_BIN" : "MVMC_150_BIN"
            if haskey(ENV, key)
                run_mvmc_150(list; opt_para, executable=ENV[key])
                reference = joinpath(input, "output")
                columns = change == :large ? [1:6; 9:11] : 1:11
                @test row[columns] ≈ result(reference)[columns] atol=1e-8 rtol=0
                @test filter(startswith("hist "), numbers(output_dir)) ==
                      filter(startswith("hist "), numbers(reference))
            end
        end
    end
end

@testset "GC Lanczos final bootstrap and refinement" begin
    # In the first case the initial local energy is unresolved. The second
    # visits a proposal that is accepted only after exact refinement.
    for (seed, calls, accepted, attempts, energy, variance) in (
        (22, 32, 0, 2, -5.631336752982562, 7.913135319025269),
        (17, 54, 1, 1, -4.818627956059557, 1.796825463697321),
    )
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "PLAPBC", "inputs"), input)
            list = joinpath(input, "namelist.def")
            open(joinpath(input, "modpara.def"), "a") do io
                println(io, "\nNVMCWarmUp 32\nNVMCSample 128\nRndSeed $seed")
            end
            opt_para = joinpath(input, "initial.def")
            v = parse.(Float64, split(read(opt_para, String)))
            if seed == 22
                v[7] = 40
            else
                for i in 7:3:36
                    v[i] = 800*(mod(i-1, 4)-1)
                end
            end
            write(opt_para, join(v, ' '), "\n")
            output_dir = joinpath(dir, "native")
            function capture(f, name)
                path = joinpath(dir, name)
                open(path, "w") do io
                    redirect_stdout(f, io)
                end
                return readlines(path)
            end
            log = capture("native.log") do
                run_phys_cal_from_namelist(list; mode=:fsz, opt_para, output_dir)
            end
            refinement = "GC Lanczos refinement: chain=0 calls=$calls accepted=$accepted exact_zero=0 max_precision=128"
            bootstrap = "GC Lanczos bootstrap: chains=1 attempts=$attempts exact_zero=0 numeric_zero=0 local_energy=$(attempts-1) exhausted=0"
            @test count(==(refinement), log) == 1
            @test count(==(bootstrap), log) == 1
            @test count(startswith("GC Lanczos energy check: E_coeff="), log) == 1
            result(out) = parse.(Float64, split(last(readlines(joinpath(out, "zvo_pl_out_001.dat")))))
            row = result(output_dir)
            @test row[1] ≈ energy atol=1e-9
            @test row[3] ≈ variance atol=1e-9
            if haskey(ENV, "MVMC_150_REFINED_BIN")
                reference = capture("c.log") do
                    run_mvmc_150(list; opt_para, executable=ENV["MVMC_150_REFINED_BIN"])
                end
                @test refinement in reference
                @test bootstrap in reference
                @test row ≈ result(joinpath(input, "output")) atol=1e-8 rtol=0
            end
        end
    end
end

@testset "Grand canonical first-step Power-Lanczos" begin
    mktempdir() do dir
        # This chain meets the block requirements, but its 10 samples
        # give inconsistent forward and reverse Hamiltonian estimates.
        ref = joinpath(@__DIR__, "reference", "mvmc150", "gc", "PLFirstLanczos")
        input = joinpath(dir, "inputs")
        cp(joinpath(ref, "inputs"), input)
        list = joinpath(input, "namelist.def")
        opt_para = joinpath(input, "initial.def")
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), r"NVMCSample +8192" => "NVMCSample 10"))
        output_dir = joinpath(dir, "native")
        @test_throws "anti-Hermitian" run_phys_cal_from_namelist(
            list; mode=:cmp, opt_para, output_dir,
        )
        @test !isfile(joinpath(output_dir, "zvo_pl_out_001.dat"))
        @test !isfile(joinpath(output_dir, "zvo_gc_pl_number_001.dat"))
        if haskey(ENV, "MVMC_150_BIN")
            @test_throws ProcessFailedException run_mvmc_150(list; opt_para)
        end
    end
    for (name, inactive_spin) in (("FirstLanczos", false), ("FirstLanczos", true),
                                 ("FiniteSpin", false), ("APBC", false))
        mktempdir() do dir
            ref=joinpath(@__DIR__, "reference", "mvmc150", "gc", "PL$name")
            input=joinpath(dir, "inputs")
            cp(joinpath(ref, "inputs"), input)
            if inactive_spin
                params = joinpath(input, "modpara.def")
                text = read(params, String)
                @test occursin(r"NSPGaussLeg +1\b", text)
                @test occursin(r"NSPStot +0\b", text)
                write(params, replace(text, r"NSPStot +0" => "NSPStot 1"))
            end
            list=joinpath(input, "namelist.def")
            opt_para=joinpath(input, "initial.def")
            output_dir=joinpath(dir, "native")
            mode=name=="APBC" ? :fsz : :cmp
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            key=name=="FiniteSpin" ? "MVMC_150_REFINED_BIN" : "MVMC_150_BIN"
            if haskey(ENV, key)
                run_mvmc_150(list; opt_para, executable = ENV[key])
                push!(outputs, joinpath(input, "output"))
            end
            for out in outputs
                @test !isfile(joinpath(out, "zvo_gc.dat"))
                for file in readdir(joinpath(ref, "expected"))
                    actual=readlines(joinpath(out, file))
                    expected=readlines(joinpath(ref, "expected", file))
                    @test length(actual)==length(expected)
                    for (a, b) in zip(actual, expected)
                        if startswith(b, "# c0")
                            vals(s) = parse.(Float64, last.(split.(split(s)[2:end], '=')))
                            @test vals(a) ≈ vals(b) atol=1e-9
                        elseif startswith(b, "#")
                            @test a==b
                        else
                            x, y=split(a), split(b)
                            if occursin("number", file)
                                @test popfirst!(x)==popfirst!(y)
                            end
                            @test parse.(Float64, x) ≈ parse.(Float64, y) atol=1e-8 rtol=0
                        end
                    end
                end
            end
        end
    end
end

@testset "Independent first-step Lanczos operator" begin
    for name in ("hop", "inter", "both", "zero")
        mktempdir() do dir
            ref=joinpath(@__DIR__, "reference", "mvmc150", "stabilized")
            (; list, input, opt_para, mode) =
                prepare_stabilized_input(dir, "hubbard_chain_real", 1; independent=true)
            if name=="zero"
                # Keep the independent basis nontrivial while H is zero.
                cp(joinpath(input, "trans.def"), joinpath(input, "lstrans.def"))
                open(io->println(io, "LsTrans lstrans.def"), list, "a")
                for file in ("trans.def", "interall.def")
                    path=joinpath(input, file)
                    rows=readlines(path)
                    for i in 6:length(rows)
                        rows[i]=join(split(rows[i])[1:end-2], " ")*" 0 0"
                    end
                    write(path, join(rows, "\n"), "\n")
                end
            else
                open(list, "a") do io
                    name=="hop" || println(io, "LsInterAll lsinterall.def")
                    name=="inter" || println(io, "LsTrans trans.def")
                end
            end
            output_dir=joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                push!(outputs, joinpath(input, "output"))
            end
            for out in outputs
                lines=readlines(joinpath(out, "zvo_pl_out_001.dat"))
                if name=="zero"
                    vals=parse.(Float64, split(lines[3]))
                    @test all(iszero, vals[1:6])
                    @test vals[7:8] == [0.5, 256.0]
                    @test vals[12] == 0
                    continue
                end
                expected=readlines(joinpath(ref, "independent_$name.dat"))
                @test lines[1:2]==expected[1:2]
                @test parse.(Float64, split(lines[3])) ≈ parse.(Float64, split(expected[3])) atol=1e-8 rtol=0
            end
        end
    end
end
