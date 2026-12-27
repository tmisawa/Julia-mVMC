using Test
using MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData, OrbitalTerm
using MVMCExpertModeParsers: GutzwillerTerm, JastrowTerm, DoublonHolon2SiteIndex,
    DoublonHolon4SiteIndex, ChargeRBMPhysLayerTerm
using MVMCOptimizers: VMCOptimizationState, OptDataPoint

# Independent literal C avevar.c contract: n=2+NPara; NSROptItrSmp=1
# emits complex values with zero deviation, otherwise complex means and sample deviations.
@testset "unit/data_io: C optimization window" begin
    data = ExpertModeData()
    data.modpara.n_orbital_idx = 1
    data.modpara.nsr_opt_itr_smp = 1
    data.orbital_terms = [OrbitalTerm(0, 0, 0, 7.0 + 2.0im, true),
        OrbitalTerm(1, 1, 0, 7.0 + 2.0im, true)]
    state = VMCOptimizationState(2, 1, 0, 1, 1, 1, false, false)
    state.energy.etot = -3.0 + 0.25im
    state.energy.etot2 = 11.0 + 0.5im # Not E² inferred from E.
    MVMCOptimizers.store_opt_data!(data, state, 0)
    @test state.opt_data[1].parameters == ComplexF64[7 + 2im]
    @test state.opt_data[1].energy_squared == 11 + 0.5im
    unpack_parameters!(data, ComplexF64[99])
    @test state.opt_data[1].parameters == ComplexF64[7 + 2im]
    @test_throws ArgumentError MVMCOptimizers.store_opt_data!(data, state, 2)
    mktempdir() do output
        MVMCOptimizers.output_opt_data!(data, state; output_dir=output)
        lines = readlines(joinpath(output, "zqp_opt.dat"))
        @test length(lines) == 1
        @test parse.(Float64, split(only(lines))) == [-3, 0.25, 0, 11, 0.5, 0, 7, 2, 0]
        @test read_opt_para_file!(data, joinpath(output, "zqp_opt.dat")) == 1
        @test pack_parameters(data) == ComplexF64[7 + 2im]
        @test readdir(output) == ["zqp_opt.dat"] # C creates no children for window1.
    end

    data.modpara.nsr_opt_itr_smp = 2
    state.opt_data = [OptDataPoint(-3 + 1im, 11 + 2im, ComplexF64[7 + 2im]),
        OptDataPoint(1 + 3im, 15 + 6im, ComplexF64[11 + 6im])]
    mktempdir() do output
        MVMCOptimizers.output_opt_data!(data, state; output_dir=output)
        lines = readlines(joinpath(output, "zqp_opt.dat"))
        @test length(lines) == 1
        # Literal independent means; deviations sqrt(sum |delta|²/(n-1)).
        # Exact binary sums here; permit only a few sqrt rounding ulps.
        @test isapprox(parse.(Float64, split(only(lines))),
            [-1, 2, sqrt(10), 13, 4, 4, 9, 4, 4]; atol=0.0, rtol=4eps(Float64))
        child = readlines(joinpath(output, "zqp_orbital_opt.dat"))
        @test child[1:5] == ["======================", "NOrbitalIdx  1",
            "======================", "======================", "======================"]
        @test parse.(Float64, split(child[6])) == [0, 9, 4]
    end
    @testset "invalid windows fail before opening files" begin
        for invalid in (OptDataPoint[], [state.opt_data[1]],
            [state.opt_data[1], OptDataPoint(0im, 0im, ComplexF64[])])
            state.opt_data = invalid
            mktempdir() do output
                @test_throws ArgumentError MVMCOptimizers.output_opt_data!(data, state; output_dir=output)
                @test isempty(readdir(output))
            end
        end
    end
    @testset "sparse declared/shared/reserved DH RBM OptTrans ranges" begin
        sparse = ExpertModeData()
        sparse.n_gutzwiller_idx = 3
        sparse.n_jastrow_idx = 2
        sparse.gutzwiller_terms = [GutzwillerTerm(0, 1 + 0im, true)]
        sparse.jastrow_terms = [JastrowTerm(0, 1, 4 + 0im, true)]
        sparse.doublon_holon_2site_indices = [DoublonHolon2SiteIndex(zeros(Int, 0, 2))]
        sparse.doublon_holon_4site_indices = [DoublonHolon4SiteIndex(zeros(Int, 0, 4))]
        sparse.doublon_holon_2site_params = ComplexF64.(6:11)
        sparse.doublon_holon_4site_params = ComplexF64.(12:21)
        sparse.charge_rbm_phys_layer_terms = [ChargeRBMPhysLayerTerm(0, 24 + 0im, true, 2)]
        sparse.modpara.n_orbital_idx = 4
        sparse.orbital_terms = [OrbitalTerm(0, 1, 1, 26.0 + 0.0im, true),
            OrbitalTerm(1, 0, 1, 26.0 + 0.0im, true)]
        sparse.opt_trans = ComplexF64[29, 30]
        sparse.modpara.nsr_opt_itr_smp = 2
        # Caller-owned reserved values, not assumptions about C malloc contents.
        sparse.retained_parameters[:gutzwiller] = ComplexF64.(1:3)
        sparse.retained_parameters[:jastrow] = ComplexF64.(4:5)
        sparse.retained_parameters[:charge_rbm_phys_layer_terms] = ComplexF64.(22:24)
        sparse.retained_parameters[:slater] = ComplexF64.(25:28)
        snapshot = VMCOptimizationState(2, 1, 21, 30, 1, 1, false, false)
        # Explicit offsets: G3 J2 DH6 DH10 RBM3 Slater4 Trans2.
        expected = ComplexF64.(1:30)
        MVMCOptimizers.store_opt_data!(sparse, snapshot, 0)
        MVMCOptimizers.store_opt_data!(sparse, snapshot, 1)
        @test snapshot.opt_data[1].parameters == expected
        mktempdir() do output
            MVMCOptimizers.output_opt_data!(sparse, snapshot; output_dir=output)
            values = parse.(Float64, split(read(joinpath(output, "zqp_opt.dat"), String)))
            @test length(values) == 96 # 3*(NPara30+2).
            @test values[7:3:end] == real.(expected)
            for (family, header, width, first) in [
                ("gutzwiller", "NGutzwillerIdx  3", 3, 1),
                ("jastrow", "NJastrowIdx  2", 2, 4),
                ("doublonHolon2site", "NDoublonHolon2siteIdx  1", 6, 6),
                ("doublonHolon4site", "NDoublonHolon4siteIdx  1", 10, 12),
                ("chargeRBM_physlayer", "NChargeRBM_PhysLayerIdx  3", 3, 22),
                ("orbital", "NOrbitalIdx  4", 4, 25),
                ("trans", "NQPOptTrans  2", 2, 29)]
                child = readlines(joinpath(output, "zqp_" * family * "_opt.dat"))
                @test child[2] == header
                @test length(child) == width + 5
                @test [parse(Float64, split(line)[2]) for line in child[6:end]] ==
                    real.(expected[first:first+width-1])
            end
        end
    end
    @testset "OrbitalAntiParallel plus doubled OrbitalParallel" begin
        split = ExpertModeData()
        split.i_flg_orbital_general = 1
        split.i_flg_orbital_anti_parallel = 1
        split.i_flg_orbital_parallel = 1
        split.n_orbital_anti_parallel = 3
        split.modpara.n_orbital_idx = 7 # Anti3 + 2*Parallel2.
        split.modpara.nsr_opt_itr_smp = 2
        history = VMCOptimizationState(2, 1, 0, 7, 1, 1, true, false)
        history.opt_data = [OptDataPoint(0, 0, ComplexF64.(1:7)),
            OptDataPoint(0, 0, ComplexF64.(1:7))]
        mktempdir() do output
            MVMCOptimizers.output_opt_data!(split, history; output_dir=output)
            anti = readlines(joinpath(output, "zqp_orbitalAntiParallel_opt.dat"))
            parallel = readlines(joinpath(output, "zqp_orbitalParallel_opt.dat"))
            @test anti[2] == "NOrbitalAntiParallelIdx  3"
            @test parallel[2] == "NOrbitalParallelIdx  4"
            @test length(anti) == 8
            @test length(parallel) == 9
            @test [parse(Float64, Base.split(line)[2]) for line in parallel[6:end]] == [4, 5, 6, 7]
        end
        split.n_orbital_anti_parallel = 2 # Leaves odd Parallel width5: invalid doubled layout.
        mktempdir() do output
            @test_throws ArgumentError MVMCOptimizers.output_opt_data!(split, history; output_dir=output)
            @test isempty(readdir(output))
        end
    end
    @testset "six-site declared layout is NPara+2, not 38 expanded rows" begin
        six = ExpertModeData()
        six.n_gutzwiller_idx = 1
        six.n_jastrow_idx = 1
        six.modpara.n_orbital_idx = 12
        six.modpara.nsr_opt_itr_smp = 1
        six.orbital_terms = [OrbitalTerm(i, j, mod(6i + j, 12), 0.0im, true)
            for i in 0:5 for j in 0:5]
        single = VMCOptimizationState(6, 3, 2, 14, 1, 1, false, false)
        single.opt_data = [OptDataPoint(-1.0, 2.0, ComplexF64.(1:14))]
        mktempdir() do output
            MVMCOptimizers.output_opt_data!(six, single; output_dir=output)
            lines = readlines(joinpath(output, "zqp_opt.dat"))
            @test length(lines) == 1
            @test parse.(Float64, split(only(lines))) ==
                collect(Iterators.flatten((value, 0.0, 0.0) for value in [-1, 2, collect(1:14)...]))
            @test length(split(only(lines))) == 48
        end
    end
end

@testset "mVMC 1.5.0 first-step Lanczos failure policy" begin
    moments = zeros(ComplexF64, 16)
    energy = MVMCOptimizers._lanczos_energy
    indices = [3, 4, 11, 12, 16]
    # A state with zero mean energy can have a nonsingular overlap.
    moments[indices] = [0, 1, 1, 0, 1]
    @test energy(moments, 100) == (-1.0, 0.0, -1.0)
    moments[indices] = [-1, 4, 0, -4, 8]
    @test energy(moments, 100)[1] == -4 / 3
    moments[16] = Inf
    @test_throws "non-finite moments" energy(moments, 100)
    moments[indices] = [1, 1 + 256eps(Float64), 2, 1, 2]
    @test_throws "singular overlap" energy(moments, 100)
    moments[indices] = [0, 1, -1, 0, 1]
    @test_throws "singular alpha equation" energy(moments, 100)
    # These nearly dependent moment combinations produce a negative
    # discriminant in binary64 even though the overlap is nonsingular.
    moments[indices] = [0.2, 6, -5.92, 1.2000000000000002, 4]
    @test_throws "negative alpha discriminant" energy(moments, 100)
end

@testset "First-step Lanczos with cancelling spin-chain moments" begin
    # Nearby binary64 sums from the 16-site spin-chain fixture. Their
    # expanded discriminants lose about 30 bits to cancellation.
    moments = zeros(ComplexF64, 16)
    for (h1, h21, h22, h3) in (
        (-6.0948914076141785, 37.15399098555394, 37.15691267273214, -226.52824918564218),
        (-6.0948914076141785, 37.15399098555394, 37.15691267273213, -226.5282491856421),
        (-6.094891407614179, 37.15399098555397, 37.15691267273213, -226.5282491856423),
    )
        moments[[3, 4, 11, 12, 16]] = [h1, h21, h22, h3, 1381.2333670551463]
        e, _, alpha = MVMCOptimizers._lanczos_energy(moments, 5000)
        a, b, c, d = BigFloat.((h1, h21, h22, h3))
        aa = b*(b+c) - 2a*d
        bb = d - a*b
        cc = b*(b+c)^2 - a^2*b*(b+2c) + 4a^3*d - 2a*(2b+c)*d + d^2
        @test alpha ≈ Float64((bb-sqrt(cc))/aa) atol=1e-11 rtol=0
        @test e ≈ -6.098695117701312 atol=1e-11 rtol=0
    end
end

@testset "C-order first-step Lanczos from real Kondo guide moments" begin
    # C 1.5.0, Kondo chain, 23 samples, DLanczosGuideEps=1e12.
    # With these moments the last bit of pow(H1, 3) affects all three outputs.
    if MVMCOptimizers.USE_GLIBC_MATH
        moments = zeros(ComplexF64, 16)
        moments[[3,4,11,12,16]] = [-12.678274460102228, 160.73865678452256,
            160.7506197221959, -2038.0405948551845, 25840.765494511706]
        result = MVMCOptimizers._lanczos_energy(moments, 23; reference_order=true)
        @test collect(result) ≈ [-12.837205983805188, 0.026482944372206038,
                                0.07911514195902776] atol=1e-10 rtol=0
    end
end
