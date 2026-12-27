@testset "General BackFlow workspace and explicit state checks" begin
    M = MVMCOptimizers
    prefix = "MVMC_BF_FSZ_"
    names = ("PF_UPDATE_ARGUMENT_CHECK", "INV_UPDATE_ARGUMENT_CHECK",
             "MATRIX_FREE_ARGUMENT_CHECK", "PF_UPDATE_EXPLICIT_STATE_CHECK",
             "INV_UPDATE_EXPLICIT_STATE_CHECK")
    flags = [prefix*name=>"1" for name in names]
    for (i, field) in enumerate((:pf_arguments, :inverse_arguments, :column_arguments,
                                 :explicit_pf, :explicit_inverse))
        withenv(flags[i]) do
            opts = M.bf_fsz_check_options(M.serial_context())
            @test getproperty(opts, field)
            @test opts.check_columns == (i == 3)
        end
    end
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        data = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(data, initial)
        MVMCExpertModeParsers.init_qp_weight!(data)
        opts = withenv(flags...) do
            M.bf_fsz_check_options(M.serial_context())
        end
        check = M.bf_check_workspace(data, opts)
        u = M.BFUpdates(UInt64, 6, 2, 6, 5, check, opts)
        for affected in (Int[], [0], [7], [1,1], [1,2,3,4,5])
            empty!(u.affected)
            append!(u.affected, affected)
            @test_throws "Invalid BackFlow FSZ affected" M.bf_check_pf_arguments!(check, u)
            @test_throws "Invalid BackFlow FSZ inverse" M.bf_check_inv_arguments!(check, u)
        end
        empty!(u.affected)
        append!(u.affected, [2,6])
        # More memory is allocated than this two-column trial needs.
        M.bf_check_pf_arguments!(check, u)
        M.bf_check_inv_arguments!(check, u)
        @test check.probed_pf && check.probed_inverse
        @test !M.bf_valid_pf_workspace(u, u.pf, u.inverse, u.update, u.factor, u.pivots)
        @test !M.bf_valid_inv_workspace(u, u.inverse, view(u.inverse,:,:,2), u.work)
        resize!(u.pivots, 3)
        @test_throws "Invalid BackFlow FSZ Pfaffian" M.bf_check_pf_arguments!(check, u)
        u.work = u.work[:,1:3]
        @test_throws "Invalid BackFlow FSZ inverse" M.bf_check_inv_arguments!(check, u)

        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 24"))
        output_dir = joinpath(dir, "checked")
        reference = joinpath(dir, "plain")
        @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir=reference).status == 0
        withenv(flags...) do
            @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
        end
        for name in readdir(reference)
            endswith(name, "_001.dat") && name != "zvo_time_001.dat" || continue
            @test read(joinpath(output_dir, name)) == read(joinpath(reference, name))
        end
    end
end
