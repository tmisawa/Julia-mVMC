using Test
using MVMCOptimizers
using MVMCExpertModeParsers

@testset "Grand canonical projected zeros" begin
    cancels = MVMCOptimizers.gc_zero_translation_sum
    for phase in (1.0, 1.0im, 1.0-1.0im)
        # A floating-point reduction loses the low bit before the cancellation.
        x = phase .* ComplexF64[1, 0x1p-53, -1]
        @test !cancels(x)
        @test cancels([x; -phase*0x1p-53])
        @test !cancels([x; -phase*0x1p-53; phase*nextfloat(0.0)])
    end
    @test_throws ErrorException cancels([Inf, -Inf])
    @test_throws ErrorException cancels([1.0, NaN*im])

    # Reinitializing a stored SR state can require a different sector
    # after the pairing matrix becomes antisymmetric.
    function support(spin, initial; boundary_zero = false)
        modpara = (; nsite = 8, nsp_gauss_leg = 8, nsp_stot = spin, gc_init_nelec = initial)
        return (; triplet = true, boundary_zero, data = (; modpara))
    end
    initial_count = MVMCOptimizers.gc_initial_count
    @test initial_count(support(0, 3), 6) == 0
    @test initial_count(support(0, 3; boundary_zero = true), 6) == 4
    @test initial_count(support(0, 9), 6) == 8
    @test initial_count(support(0, 9), 4) == 4
    @test MVMCOptimizers.gc_spin_sectors(support(1, -1), 8) == [3, 5, 1, 7]
    @test MVMCOptimizers.gc_spin_sectors(support(1, 14), 14, 6) == [3, 7, 1, 5]

    root = joinpath(@__DIR__, "reference", "mvmc150", "gc")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "MomentumProjection", "inputs"), input)
        list = joinpath(input, "namelist.def")
        params = joinpath(input, "modpara.def")
        opt_para = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        trans = joinpath(input, "qptransidx.def")
        rows = readlines(trans)
        rows[6:9] = ["0 0.25 0", "1 0 -0.25", "2 -0.25 0", "3 0 0.25"]
        write(trans, join(rows, '\n'), "\n")
        original = read(params, String)
        for n in (0, 8), g in (1, 8)
            write(params, original, "NGCInitNelec $n\nNSPGaussLeg $g\n")
            @test_throws "nonzero grand canonical configuration" run_phys_cal_from_namelist(
                list; mode = :cmp, opt_para, output_dir,
            )
            if haskey(ENV, "MVMC_150_BIN")
                @test_throws ProcessFailedException run_mvmc_150(list; opt_para)
            end
        end
    end

    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "PLFirstLanczos", "inputs"), input)
        list = joinpath(input, "namelist.def")
        params = joinpath(input, "modpara.def")
        opt_para = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        # F = [0 1; -1 0] has no S=0 component at N=2.
        write(opt_para, "0 0 0 0 0 0  0 0 0  1 0 0  -1 0 0  0 0 0\n")
        original = read(params, String)
        for mode in (0, 1)
            write(params, original, "NSPGaussLeg 8\nNLanczosMode $mode\nNLanczosEstimatorMode $mode\n")
            @test_throws "NGCInitNelec=2 is forbidden" run_phys_cal_from_namelist(
                list; mode = :cmp, opt_para, output_dir,
            )
            if haskey(ENV, "MVMC_150_BIN")
                @test_throws ProcessFailedException run_mvmc_150(list; opt_para)
            end
        end
    end
end

@testset "Grand canonical weights include the sampling amplitude" begin
    weight = MVMCOptimizers.gc_reweight
    @test weight((3im, log(2.0)), log(3.0)) ≈ 4.0
    @test weight((2.0, 0.0), log(4.0)) ≈ 0.25
    @test_throws ErrorException weight((0im, 0.0), 0.0)
    @test_throws ErrorException weight((1.0, 0.0), -Inf)
end

@testset "GC momentum projection with tiny restarted orbitals" begin
    root = joinpath(@__DIR__, "reference", "mvmc150", "gc", "MomentumProjection")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "inputs"), input)
        list = joinpath(input, "namelist.def")
        opt_para = joinpath(input, "initial.def")
        values = parse.(Float64, split(read(opt_para, String)))
        # The final 16 triplets are the pairing matrix. The k=π translation
        # weights exclude vacuum, so losing this scale removes all support.
        values[end-3*16+1:end] .*= 1e-30
        write(opt_para, join(values, ' '), "\n")
        params = joinpath(input, "modpara.def")
        base = read(params, String)
        numbers(path) = parse.(Float64, split(read(path, String)))
        for rw in (0, 1)
            write(params, base, "\nreweight $rw\nNVMCWarmUp 64\nNVMCSample 128\n")
            output_dir = joinpath(dir, "julia$rw")
            run_phys_cal_from_namelist(list; mode=:cmp, opt_para, output_dir)
            row = numbers(joinpath(output_dir, "zvo_out_001.dat"))
            @test row[1:2] ≈ [-0.4189282774445769, -0.018342612038341054] atol=1e-12
            @test numbers(joinpath(output_dir, "zvo_gc.dat")) ≈ [2,4,0] atol=1e-12
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                @test row ≈ numbers(joinpath(input, "output", "zvo_out_001.dat")) atol=1e-12
            end
        end
    end
end

@testset "mVMC 1.5.0 grand canonical measurements" begin
    root = joinpath(@__DIR__, "reference", "mvmc150", "gc")
    for name in
        ("AntiParallel", "MomentumProjection", "APBC_chain", "SpinProjection", "S1", "S2")
        @testset "$name, reweight=$rw" for rw in (0, 1)
            mktempdir() do dir
                input = joinpath(dir, "inputs")
                cp(joinpath(root, name, "inputs"), input)
                list = joinpath(input, "namelist.def")
                # At G=1 there is no spin projection. Compare a nonzero
                # NSPStot to the same six reference files generated at S=0.
                if name == "MomentumProjection" && rw == 1
                    params = joinpath(input, "modpara.def")
                    write(params, replace(read(params, String), r"NSPStot +0" => "NSPStot 1"))
                    @test MVMCExpertModeParsers.parse_expert_mode_files(list).modpara.nsp_stot == 1
                end
                open(io -> println(io, "\nreweight $rw"), joinpath(input, "modpara.def"), "a")
                opt_para = joinpath(input, "initial.def")
                mode = name == "APBC_chain" ? :fsz : :cmp
                output_dir = joinpath(dir, "julia")
                run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                external = haskey(ENV, "MVMC_150_BIN")
                external && run_mvmc_150(list; opt_para)
                numbers(path) = parse.(Float64, split(read(path, String)))
                for path in readdir(joinpath(root, name, "expected"); join = true)
                    file = basename(path)
                    expected = numbers(path)
                    @test numbers(joinpath(output_dir, file)) ≈ expected atol=1e-9 rtol=0
                    if external
                        out = file == "zvo_gc.dat" ? input : joinpath(input, "output")
                        @test numbers(joinpath(out, file)) ≈ expected atol=1e-9 rtol=0
                    end
                end
                parse_data() = MVMCExpertModeParsers.parse_expert_mode_files(list)
                params = joinpath(input, "modpara.def")
                original = read(params, String)
                if name == "MomentumProjection" && rw == 0
                    for line in ("Nsite 23171", "NSPGaussLeg 165191050", "NSPGaussLeg 0")
                        write(params, original * line * "\n")
                        @test_throws ErrorException parse_data()
                        if external
                            @test_throws ProcessFailedException run_mvmc_150(list; opt_para)
                        end
                    end
                end
                for line in ("NGCInitNelec 11", "NExUpdatePath 1", "2Sz 2", "NSRCG 1")
                    write(params, original*line*"\n")
                    @test_throws ErrorException parse_data()
                end
                write(params, original)
                if mode == :cmp
                    file = joinpath(input, "anomalousg.def")
                    valid = read(file, String)
                    for row in
                        ("1 0 0 0 0", "2 0 0 0 1", "1 5 0 0 1", "1 0 2 0 1", "1 0 0 0")
                        lines = readlines(file)
                        lines[end] = row
                        write(file, join(lines, "\n")*"\n")
                        @test_throws ErrorException parse_data()
                    end
                    write(file, valid)
                    write(params, original*"NGrandCanonical 0\n")
                    @test_throws ErrorException parse_data()
                end
            end
        end
    end
end

@testset "mVMC 1.5.0 grand canonical SR" begin
    for (name, mode) in (("S1", :cmp), ("APBC_chain", :fsz)), rw in (0, 1)
        root = joinpath(@__DIR__, "reference", "mvmc150", "gc", name)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(root, "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"NVMCCalMode +1"=>"NVMCCalMode 0",
                    r"NSROptItrStep +\d+"=>"NSROptItrStep 3",
                    r"NSROptItrSmp +\d+"=>"NSROptItrSmp 1",
                    r"DSROptStepDt +[^\n]+"=>"DSROptStepDt 0.002",
                ),
            )
            open(io -> println(io, "\nreweight $rw"), params, "a")
            if name=="S1"
                write(
                    list,
                    replace(
                        read(list, String),
                        r"(?m)^(AnomalousG|NBodyG|OneBodyG|TwoBodyG).+\n"=>"",
                    ),
                )
            end
            initial_def = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "julia")
            run_para_opt_from_namelist(list; mode, initial_def, output_dir, nsteps = 3)
            external = haskey(ENV, "MVMC_150_BIN")
            external && run_mvmc_150(list; opt_para = initial_def)
            numbers(path) = parse.(Float64, split(read(path, String)))
            for (julia, c) in (
                ("zvo_out.dat", "zvo_out_001.dat"),
                ("zvo_var.dat", "zvo_var_001.dat"),
                ("zqp_opt.dat", "zqp_opt.dat"),
                ("zvo_gc.dat", "zvo_gc.dat"),
            )
                expected = numbers(joinpath(root, "sr", c[5:end]))
                @test numbers(joinpath(output_dir, julia)) ≈ expected atol=1e-9 rtol=0
                if external
                    out = c=="zvo_gc.dat" ? input : joinpath(input, "output")
                    @test numbers(joinpath(out, c)) ≈ expected atol=1e-9 rtol=0
                end
            end
        end
    end
end

@testset "GC anti-parallel orbital input" begin
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "MomentumProjection", "inputs"), input)
        list = joinpath(input, "namelist.def")
        params = joinpath(input, "modpara.def")
        path = joinpath(input, "orbitalidx.def")
        initial = joinpath(input, "initial.def")
        external = haskey(ENV, "MVMC_150_BIN")
        parse_input() = MVMCExpertModeParsers.parse_expert_mode_files(list)
        function reject()
            @test_throws ErrorException parse_input()
            if external
                @test_throws ProcessFailedException run_mvmc_150(list; opt_para=initial)
            end
        end

        original = readlines(path)
        original_params = read(params, String)
        for invalid in ("garbage", "2147483648", "0 trailing")
            write(params, original_params, "2Sz $invalid\n2Sz 0\n")
            reject()
        end
        write(params, original_params)
        for (row, invalid) in (
            (2, "NOrbitalIdx 0"), (2, "NOrbitalIdx 1073741824"), (3, "ComplexType 2"),
            (3, "ComplexType 1 extra"), (6, ""), (6, "0 0 0 # comment"),
            (6, "0 0 0 1 1"), (6, "0 0 18446744073709551616"), (6, "0 0 16"),
            (6, "0 0 0 -2147483649"), (6, "0 0 0 2147483648"),
            (6, "0 4 0"), (7, "0 0 1"), (22, "0 2"), (22, "0 0 0"),
            (22, "16 0"), (23, "0 1"), (37, "15 1" * repeat(" ", 4091)),
        )
            lines = copy(original)
            lines[row] = invalid
            write(path, join(lines, "\n") * "\n")
            reject()
        end
        for lines in (original[1:end-1], [original; "0 0"])
            write(path, join(lines, "\n"))
            reject()
        end
        # The two aliases are mutually exclusive. Either spelling is valid.
        names = read(list, String)
        write(path, join(original, "\n"))
        write(list, names * "\nOrbital orbitalidx.def\n")
        reject()
        write(list, replace(names, "OrbitalAntiParallel" => "Orbital"))
        lines = copy(original)
        lines[2] = "Count 16"
        lines[3] = "Complex 1"
        lines[22], lines[37] = "15 1", "0 0"
        lines[7] *= " -1"
        for sign in (typemin(Cint), typemax(Cint))
            lines[6] = "0 0 0 $sign"
            write(path, join(lines, "\n"))
            @test parse_input().orbital_terms[1].sign == 1
            external && run_mvmc_150(list; opt_para=initial)
        end
        lines[6] = original[6]
        write(path, join(lines, "\n") * "\n  \n")
        data = parse_input()
        @test data.orbital_terms[2].sign == 1
        @test all(data.optimization_flags[end-1:end])
        external && run_mvmc_150(list; opt_para=initial)

        write(params, replace(read(params, String), r"NMPTrans +4" => "NMPTrans -4"))
        reject() # Three columns are not enough for anti-periodic input.
        for row in 6:21
            row == 7 || (lines[row] *= " 1")
        end
        write(path, join(lines, "\n"))
        @test parse_input().orbital_terms[2].sign == -1
        external && run_mvmc_150(list; opt_para=initial)
        lines[7] = "0 1 1 0"
        write(path, join(lines, "\n"))
        reject()
    end
end
