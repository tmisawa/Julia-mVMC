using Test, MVMCOptimizers
@testset "FSZ first-step Power-Lanczos with spin-flip hopping" begin
    mktempdir() do dir
        root = joinpath(@__DIR__, "reference")
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "hubbard_chain_fsz", "inputs"), input)
        list = joinpath(input, "namelist.def")
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NLanczosMode +0"=>"NLanczosMode 1",
            r"NVMCCalMode +0"=>"NVMCCalMode 1",
            r"NVMCSample +\d+"=>"NVMCSample 256"))
        initial = joinpath(input, "initial.def")
        output_dir = joinpath(dir, "native")
        run_phys_cal_from_namelist(list; mode=:fsz, opt_para=initial, output_dir)
        external = haskey(ENV, "MVMC_150_BIN")
        external && run_mvmc_150(list; opt_para=initial)
        numbers(path) = parse.(Float64, split(last(readlines(path))))
        for table in ("ls_out", "ls_qqqq", "ls_support", "out")
            file = "zvo_$(table)_001.dat"
            oracle = numbers(joinpath(root, "mvmc150", "fsz_lanczos", file))
            @test numbers(joinpath(output_dir, file)) ≈ oracle atol=1e-9 rtol=0 nans=true
            if external
                @test numbers(joinpath(input, "output", file)) ≈ oracle atol=1e-9 rtol=0 nans=true
            end
        end
        write(params, replace(read(params, String),
            r"Ncond +6" => "Ncond 4", r"NExUpdatePath +0" => "NExUpdatePath 4"))
        @test_throws "FSZ Lanczos requires NExUpdatePath=0" run_phys_cal_from_namelist(
            list; mode=:fsz, opt_para=initial, output_dir)
    end
end
