using Test
using LinearAlgebra: BLAS
using MVMCOptimizers
using MVMCExpertModeParsers
using MVMCExpertModeParsers:
    ExpertModeData,
    ModParaParameters,
    TransferTerm,
    GutzwillerTerm,
    JastrowTerm,
    ChargeRBMPhysLayerTerm,
    ChargeRBMHiddenLayerTerm,
    ChargeRBMPhysHiddenTerm

if !isdefined(@__MODULE__, :make_minimal_data_for_rbm_diff_tests)
    include(joinpath(@__DIR__, "helpers", "mock_data.jl"))
end

@testset "unit/vmc_main_cal: set_projection_diff!" begin
    n_proj = 3
    ele_proj_cnt = [5, 0, -2]
    sr_opt_o = fill(99.0 + 99.0im, 2 * (n_proj + 1))

    MVMCOptimizers.set_projection_diff!(sr_opt_o, ele_proj_cnt, n_proj)

    @test sr_opt_o[1] == 1.0 + 0.0im
    @test sr_opt_o[2] == 0.0 + 0.0im
    for i = 0:(n_proj - 1)
        @test sr_opt_o[(i + 1) * 2 + 1] == ComplexF64(ele_proj_cnt[i + 1])
        @test sr_opt_o[(i + 1) * 2 + 2] == 0.0 + 0.0im
    end
end

@testset "unit/vmc_main_cal: set_rbm_diff!" begin
    @testset "physical layer only" begin
        data = make_minimal_data_for_rbm_diff_tests(nsite = 1, nneuron_charge = 0)
        data.charge_rbm_phys_layer_terms = [ChargeRBMPhysLayerTerm(0, 0.0 + 0.0im, false, 0)]

        rbm_cnt = ComplexF64[2.0 + 3.0im]
        ele_num = Int[1, 0]  # length = 2*nsite
        sr_opt_o = zeros(ComplexF64, 2)  # 2*n_rbm (n_rbm=1)

        MVMCOptimizers.set_rbm_diff!(sr_opt_o, rbm_cnt, ele_num, data)

        @test sr_opt_o[1] == rbm_cnt[1]
        @test sr_opt_o[2] == im * rbm_cnt[1]
    end

    @testset "physical + hidden + phys-hidden (charge)" begin
        data = make_minimal_data_for_rbm_diff_tests(nsite = 1, nneuron_charge = 1)
        data.charge_rbm_phys_layer_terms = [ChargeRBMPhysLayerTerm(0, 0.0 + 0.0im, false, 0)]
        data.charge_rbm_hidden_layer_terms = [ChargeRBMHiddenLayerTerm(0, 0.0 + 0.0im, false, 0)]
        data.charge_rbm_phys_hidden_terms = [ChargeRBMPhysHiddenTerm(0, 0, 0.0 + 0.0im, false, 0)]

        # rbm_cnt layout (see make_rbm_cnt):
        # [phys params... ; charge hidden neuron(s) ...]
        rbm_cnt_phys = 0.1 + 0.0im
        rbm_cnt_hidden = 0.7 + 0.0im
        rbm_cnt = ComplexF64[rbm_cnt_phys, rbm_cnt_hidden]

        ele_num = Int[1, 1]  # up=1, down=1 at site 0 => xi = 1
        sr_opt_o = zeros(ComplexF64, 6)  # 2*n_rbm with n_rbm = n_phys(1)+n_hidden(1)+n_ph(1) = 3

        MVMCOptimizers.set_rbm_diff!(sr_opt_o, rbm_cnt, ele_num, data)

        # Physical-layer derivative for idx0=0
        @test sr_opt_o[1] == rbm_cnt_phys
        @test sr_opt_o[2] == im * rbm_cnt_phys

        # Hidden-layer parameter derivative (adds tanh(hidden counter))
        t = tanh(rbm_cnt_hidden)
        @test sr_opt_o[3] == t
        @test sr_opt_o[4] == im * t

        # Phys-hidden coupling derivative: xi * tanh(hidden counter)
        xi = (ele_num[1] + ele_num[2] - 1)
        @test sr_opt_o[5] == xi * t
        @test sr_opt_o[6] == im * (xi * t)
    end
end

@testset "unit/vmc_main_cal: opt_trans_diff!" begin
    data = ExpertModeData()
    data.modpara = ModParaParameters(complex_flag = 1)
    data.opt_trans = [1.0 + 0.0im, 2.0 + 0.0im]
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_fix_weight = ComplexF64[
        2.0 + 0.0im,
        3.0 + 0.0im,
    ]

    state = MVMCOptimizers.VMCOptimizationState(1, 1, 0, 2, 4, 1, true, false)
    state.slater_matrix.pf_m .= ComplexF64[
        1.0 + 1.0im,
        2.0 - 1.0im,
        -1.0 + 0.5im,
        0.25 - 2.0im,
    ]

    ip = 5.0 - 2.0im
    sr_opt_o = fill(99.0 + 99.0im, 2 * length(data.opt_trans))

    MVMCOptimizers.opt_trans_diff!(sr_opt_o, ip, data, state)

    # The two numerators are 8-i and -5/4-5i. Check their exact
    # quotients to one rounding unit, independently of Julia's division
    # algorithm and the C compiler's complex division convention.
    expected1 = ComplexF64(42//29, 11//29)
    expected2 = ComplexF64(15//116, -55//58)
    @test sr_opt_o[1] ≈ expected1 rtol = eps(Float64)
    @test sr_opt_o[2] == im * sr_opt_o[1]
    @test sr_opt_o[3] ≈ expected2 rtol = eps(Float64)
    @test sr_opt_o[4] == im * sr_opt_o[3]
end

@testset "unit/vmc_main_cal: green_func1_real! scratch path" begin
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite = 2, nelec = 1, complex_flag = 0)
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1.0 + 0.0im]

    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 0, 1, 1, false, false)
    state.slater_matrix.inv_m_real[1:4] .= [0.5, -0.25, 0.125, 0.75]
    state.slater_matrix.pf_m_real[1] = 2.0
    state.slater_matrix.slater_elm_real .= [
        0.2,
        -0.1,
        0.4,
        0.7,
        0.3,
        0.9,
        -0.2,
        0.5,
        -0.6,
        0.8,
        0.1,
        -0.4,
        0.45,
        -0.35,
        0.25,
        0.15,
    ]

    ele_idx = [1, 0]
    ele_cfg = [-1, 0, 0, -1]
    ele_num = [0, 1, 1, 0]
    ele_proj_cnt = Int[]
    ip = ComplexF64(MVMCOptimizers.calculate_ip_real(
        state.slater_matrix.pf_m_real,
        1,
        2,
        data,
    ), 0.0)

    expected = MVMCOptimizers.green_func1(
        0,
        1,
        0,
        ip,
        ele_idx,
        ele_cfg,
        ele_num,
        ele_proj_cnt,
        data,
        state;
        all_complex = false,
    )

    scratch = MVMCOptimizers.VMCMainCalScratch(state)
    ele_idx_before = copy(ele_idx)
    ele_num_before = copy(ele_num)
    actual = MVMCOptimizers.green_func1_real!(
        0,
        1,
        0,
        ip,
        ele_idx,
        ele_cfg,
        ele_num,
        ele_proj_cnt,
        data,
        state,
        scratch,
    )

    @test actual ≈ expected
    @test ele_idx == ele_idx_before
    @test ele_num == ele_num_before

    alloc = @allocated MVMCOptimizers.green_func1_real!(
        0,
        1,
        0,
        ip,
        ele_idx,
        ele_cfg,
        ele_num,
        ele_proj_cnt,
        data,
        state,
        scratch,
    )
    @test alloc == 0
    @test ele_idx == ele_idx_before
    @test ele_num == ele_num_before
end

@testset "unit/vmc_main_cal: CalHamiltonian1 real fast path" begin
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite = 2, nelec = 1, complex_flag = 0)
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1.0 + 0.0im]
    data.transfer_terms = [
        TransferTerm(0, 1, 0.7 + 0.0im, :up),
        TransferTerm(1, 0, -0.4 + 0.0im, :down),
        TransferTerm(0, 1, 0.2 + 0.0im, :both),
    ]

    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 0, 1, 1, false, false)
    state.slater_matrix.inv_m_real[1:4] .= [0.5, -0.25, 0.125, 0.75]
    state.slater_matrix.pf_m_real[1] = 2.0
    state.slater_matrix.slater_elm_real .= [
        0.2,
        -0.1,
        0.4,
        0.7,
        0.3,
        0.9,
        -0.2,
        0.5,
        -0.6,
        0.8,
        0.1,
        -0.4,
        0.45,
        -0.35,
        0.25,
        0.15,
    ]

    ele_idx = [1, 0]
    ele_cfg = [-1, 0, 0, -1]
    ele_num = [0, 1, 1, 0]
    ele_proj_cnt = Int[]
    ip = ComplexF64(MVMCOptimizers.calculate_ip_real(
        state.slater_matrix.pf_m_real,
        1,
        2,
        data,
    ), 0.0)

    expected = MVMCOptimizers.calculate_hamiltonian(
        ip,
        copy(ele_idx),
        copy(ele_cfg),
        copy(ele_num),
        ele_proj_cnt,
        data,
        state;
        all_complex = false,
    )
    scratch = MVMCOptimizers.VMCMainCalScratch(state)
    actual = MVMCOptimizers.calculate_hamiltonian(
        ip,
        copy(ele_idx),
        copy(ele_cfg),
        copy(ele_num),
        ele_proj_cnt,
        data,
        state;
        all_complex = false,
        main_cal_scratch = scratch,
    )

    @test actual ≈ expected
    @test length(scratch.calh1_transfer_value) == 4

    proj_data = deepcopy(data)
    proj_data.n_gutzwiller_idx = 1
    proj_data.gutzwiller_idx = [0, 0]
    proj_data.gutzwiller_terms = [GutzwillerTerm(0, 0.31 + 0.0im, false)]
    proj_data.n_jastrow_idx = 1
    proj_data.jastrow_idx = [-1 0; 0 -1]
    proj_data.jastrow_terms = [JastrowTerm(0, 1, -0.17 + 0.0im, false)]
    proj_state = MVMCOptimizers.VMCOptimizationState(2, 1, 2, 2, 1, 1, false, false)
    copyto!(proj_state.slater_matrix.inv_m_real, state.slater_matrix.inv_m_real)
    copyto!(proj_state.slater_matrix.pf_m_real, state.slater_matrix.pf_m_real)
    copyto!(proj_state.slater_matrix.slater_elm_real, state.slater_matrix.slater_elm_real)
    proj_ele_cnt = zeros(Int, 2)
    MVMCOptimizers.make_proj_cnt!(proj_ele_cnt, ele_num, proj_data)

    expected_proj = MVMCOptimizers.calculate_hamiltonian(
        ip,
        copy(ele_idx),
        copy(ele_cfg),
        copy(ele_num),
        proj_ele_cnt,
        proj_data,
        proj_state;
        all_complex = false,
    )
    proj_scratch = MVMCOptimizers.VMCMainCalScratch(proj_state)
    actual_proj = MVMCOptimizers.calculate_hamiltonian(
        ip,
        copy(ele_idx),
        copy(ele_cfg),
        copy(ele_num),
        proj_ele_cnt,
        proj_data,
        proj_state;
        all_complex = false,
        main_cal_scratch = proj_scratch,
    )
    @test MVMCOptimizers._calh1_direct_projection_supported(proj_data)
    @test actual_proj ≈ expected_proj

    threaded_terms = TransferTerm[]
    for _ = 1:5
        append!(threaded_terms, data.transfer_terms)
    end
    data.transfer_terms = threaded_terms
    expected_threaded = MVMCOptimizers.calculate_hamiltonian(
        ip,
        copy(ele_idx),
        copy(ele_cfg),
        copy(ele_num),
        ele_proj_cnt,
        data,
        state;
        all_complex = false,
    )
    threaded_scratch = MVMCOptimizers.VMCMainCalScratch(state)
    old_inner_threads = get(ENV, "JULIA_MVMC_INNER_THREADS", nothing)
    ENV["JULIA_MVMC_INNER_THREADS"] = "1"
    try
        threaded_actual = MVMCOptimizers.calculate_hamiltonian(
            ip,
            copy(ele_idx),
            copy(ele_cfg),
            copy(ele_num),
            ele_proj_cnt,
            data,
            state;
            all_complex = false,
            main_cal_scratch = threaded_scratch,
            allow_inner_threads = true,
        )
        @test threaded_actual ≈ expected_threaded
        if Base.Threads.nthreads() > 1
            @test length(threaded_scratch.calh1_thread_acc) == Base.Threads.maxthreadid()
        end
    finally
        if old_inner_threads === nothing
            delete!(ENV, "JULIA_MVMC_INNER_THREADS")
        else
            ENV["JULIA_MVMC_INNER_THREADS"] = old_inner_threads
        end
    end
end

@testset "unit/vmc_main_cal: slater_elm_diff_fcmp! scratch path" begin
    data = ExpertModeData()
    data.modpara = ModParaParameters(
        nsite = 2,
        nelec = 1,
        nmp_trans = 1,
        nsp_gauss_leg = 1,
        n_orbital_idx = 4,
        complex_flag = 1,
    )
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1.0 + 0.0im]
    data.qp_weights.spgl_cos_sin = ComplexF64[1.0 + 0.0im]
    data.qp_weights.spgl_cos_cos = ComplexF64[1.0 + 0.0im]
    data.qp_weights.spgl_sin_sin = ComplexF64[1.0 + 0.0im]
    data.qp_trans = [[0, 1]]
    data.qp_trans_sgn = [[1, 1]]
    data.orbital_idx_matrix = [0 1; 2 3]
    data.orbital_sgn = ones(Int, 2, 2)

    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 4, 1, 1, true, false)
    state.slater_matrix.inv_m[1:4] .= ComplexF64[
        0.5 + 0.1im,
        -0.25 + 0.2im,
        0.125 - 0.3im,
        0.75 + 0.4im,
    ]
    state.slater_matrix.pf_m[1] = 2.0 - 0.5im

    ele_idx = [0, 1]
    ip = 1.5 + 0.25im
    expected = zeros(ComplexF64, 8)
    actual = zeros(ComplexF64, 8)

    MVMCOptimizers.slater_elm_diff_fcmp!(expected, ip, ele_idx, data, state)
    scratch = MVMCOptimizers.VMCMainCalScratch(state)
    MVMCOptimizers.slater_elm_diff_fcmp!(actual, ip, ele_idx, data, state, scratch)

    @test actual ≈ expected
    @test length(scratch.slater_buffer) == 4
    @test length(scratch.slater_trans_orb_idx) == 4
    @test length(scratch.slater_trans_orb_sgn) == 4

    baseline_alloc = @allocated MVMCOptimizers.slater_elm_diff_fcmp!(
        expected,
        ip,
        ele_idx,
        data,
        state,
    )
    scratch_alloc = @allocated MVMCOptimizers.slater_elm_diff_fcmp!(
        actual,
        ip,
        ele_idx,
        data,
        state,
        scratch,
    )
    @test scratch_alloc < baseline_alloc
    @test scratch_alloc <= 128

    fast_data = deepcopy(data)
    fast_data.n_qp_opt_trans = 1
    fast_data.qp_opt_trans = [[0, 1]]
    fast_data.qp_opt_trans_sgn = [[1, 1]]
    fallback_data = deepcopy(fast_data)
    fallback_data.qp_opt_trans = Vector{Vector{Int}}()
    fallback_data.qp_opt_trans_sgn = Vector{Vector{Int}}()

    fast_expected = zeros(ComplexF64, 8)
    fast_actual = zeros(ComplexF64, 8)
    MVMCOptimizers.slater_elm_diff_fcmp!(
        fast_expected,
        ip,
        ele_idx,
        fallback_data,
        state,
        scratch,
    )
    MVMCOptimizers.slater_elm_diff_fcmp!(
        fast_actual,
        ip,
        ele_idx,
        fast_data,
        state,
        scratch,
    )
    @test fast_actual ≈ fast_expected
end

@testset "unit/vmc_main_cal: projection ratio noalloc helper" begin
    data = make_mock_data_for_proj_tests(nsite = 4)
    data.gutzwiller_terms = [
        GutzwillerTerm(0, 0.11 + 0.7im, false),
        GutzwillerTerm(1, -0.03 - 0.4im, false),
    ]
    data.jastrow_terms = [
        JastrowTerm(0, 1, ComplexF64(0.2 + i / 100), false)
        for i = 1:data.n_jastrow_idx
    ]

    n_proj = MVMCExpertModeParsers.projection_layout(data).n_proj
    proj_cnt_old = [mod(i, 3) - 1 for i = 1:n_proj]
    proj_cnt_new = [proj_cnt_old[i] + (isodd(i) ? 2 : -1) for i = 1:n_proj]

    @test MVMCOptimizers.proj_ratio_noalloc(proj_cnt_new, proj_cnt_old, data) ≈
          MVMCOptimizers.proj_ratio(proj_cnt_new, proj_cnt_old, data)
    alloc = @allocated MVMCOptimizers.proj_ratio_noalloc(proj_cnt_new, proj_cnt_old, data)
    # Julia 1.11 reports a 16-byte accounting difference here; keep 1.12 strict
    # while still ruling out projection-buffer/data-copy regressions.
    if VERSION < v"1.12.0"
        @test alloc <= 16
    else
        @test alloc == 0
    end
end

@testset "unit/vmc_main_cal: calculate_oo!" begin
    sr_opt_size = 3
    size_2 = 2 * sr_opt_size

    sr_opt_o = ComplexF64[
        1.0 + 0.0im,
        2.0 + 0.0im,
        3.0 + 4.0im,
        -1.0 + 2.0im,
        0.5 - 0.3im,
        0.0 + 1.0im,
    ]
    @test length(sr_opt_o) == size_2

    w = 0.25
    e = 1.2 - 0.5im

    sr_opt_oo = zeros(ComplexF64, size_2 * size_2)
    sr_opt_ho = zeros(ComplexF64, size_2)

    MVMCOptimizers.calculate_oo!(sr_opt_oo, sr_opt_ho, sr_opt_o, w, e, sr_opt_size)

    # First row: <O>
    for j = 0:(size_2 - 1)
        @test sr_opt_oo[j + 1] == w * sr_opt_o[j + 1]
        @test sr_opt_ho[j + 1] == e * (w * sr_opt_o[j + 1])
    end

    # Row i=1 (0-based) is intentionally not updated by calculate_oo!
    for j = 0:(size_2 - 1)
        @test sr_opt_oo[1 * size_2 + j + 1] == 0.0 + 0.0im
    end

    # Rows i=2..size_2-1: <O†O>
    for i = 2:(size_2 - 1)
        for j = 0:(size_2 - 1)
            idx = i * size_2 + j + 1
            @test sr_opt_oo[idx] == w * sr_opt_o[j + 1] * conj(sr_opt_o[i + 1])
        end
    end
end

@testset "unit/vmc_main_cal: calculate_oo_real!" begin
    sr_opt_size = 4
    sr_opt_o = Float64[1.0, -2.0, 0.5, 3.0]
    w = 0.25
    e = -1.5

    # Use non-zero initial values to ensure in-place += semantics are preserved.
    sr_opt_oo = fill(0.1, sr_opt_size * sr_opt_size)
    sr_opt_ho = fill(-0.2, sr_opt_size)

    MVMCOptimizers.calculate_oo_real!(sr_opt_oo, sr_opt_ho, sr_opt_o, w, e, sr_opt_size)

    expected_oo = fill(0.1, sr_opt_size * sr_opt_size)
    expected_oo .+= vec(w .* (sr_opt_o * transpose(sr_opt_o)))
    @test sr_opt_oo ≈ expected_oo

    expected_ho = fill(-0.2, sr_opt_size)
    expected_ho .+= (w * e) .* sr_opt_o
    @test sr_opt_ho ≈ expected_ho
end

@testset "Streaming real SR updates use the active BLAS block" begin
    for n in (1, 7, 32, 73, 128), threaded in (false, true)
        oo = fill(-0.127, n*n+2n)
        ho = fill(0.37, n+3)
        overlap = fill(-0.127, n, n)
        gradient = fill(0.37, n)
        for k in 1:7
            values = [cos(0.3*i+0.2*k) for i in 1:n]
            o = [values; NaN; NaN]
            w, e = inv(0.31+k), -1.07*k
            BLAS.ger!(w, values, values, overlap)
            BLAS.axpy!(w * e, values, gradient)
            MVMCOptimizers.calculate_oo_real!(oo, ho, o, w, e, n; threaded)
            @test oo[1:n*n] == vec(overlap)
            @test ho[1:n] == gradient
            @test o[1:n] == values
        end
        @test all(==(-0.127), oo[n*n+1:end])
        @test all(==(0.37), ho[n+1:end])
    end
    update = MVMCOptimizers.calculate_oo_real!
    @test update(Float64[], Float64[], Float64[], 1.0, 1.0, 0) === nothing
    @test_throws ArgumentError update(Float64[], Float64[], Float64[], 1.0, 1.0, -1)
    @test_throws BoundsError update(zeros(3), zeros(2), zeros(2), 1.0, 1.0, 2)
end

@testset "unit/vmc_main_cal: finalize_oo_store_real! BLAS path" begin
    sr_opt_size = 4
    sample_size = 3
    sr_opt_o_store = [sin(0.13 * i) + cos(0.07 * i) for i = 1:(sr_opt_size * sample_size)]
    sentinel = -123.456

    sr_opt_oo = fill(sentinel, sr_opt_size * (sr_opt_size + 2))
    MVMCOptimizers.finalize_oo_store_real!(
        sr_opt_oo,
        sr_opt_o_store,
        sr_opt_size,
        sample_size;
        nsrcg = false,
        threaded = false,
    )

    expected = fill(sentinel, length(sr_opt_oo))
    for i = 1:sr_opt_size
        for j = 1:sr_opt_size
            sum_val = 0.0
            for s = 0:(sample_size - 1)
                sum_val +=
                    sr_opt_o_store[i+s*sr_opt_size] *
                    sr_opt_o_store[j+s*sr_opt_size]
            end
            expected[(i-1)+sr_opt_size*(j-1)+1] = sum_val
        end
    end

    @test sr_opt_oo[1:(sr_opt_size*sr_opt_size)] ≈
          expected[1:(sr_opt_size*sr_opt_size)]
    @test sr_opt_oo[(sr_opt_size*sr_opt_size+1):end] ==
          expected[(sr_opt_size*sr_opt_size+1):end]
end

@testset "unit/vmc_main_cal: store finalizers honor sample_start" begin
    sr_opt_size = 3
    size_2 = 2 * sr_opt_size
    total_samples = 5
    sample_start = 2
    sample_size = 2

    complex_store = ComplexF64[
        ComplexF64(sin(0.19 * i), cos(0.23 * i))
        for i = 1:(size_2 * total_samples)
    ]
    complex_oo = fill(999.0 + 0.0im, size_2 * size_2)
    MVMCOptimizers.finalize_oo_store!(
        complex_oo,
        complex_store,
        sr_opt_size,
        sample_size;
        nsrcg = false,
        threaded = false,
        sample_start = sample_start,
    )

    columns = (sample_start + 1):(sample_start + sample_size)
    active = reshape(complex_store, size_2, total_samples)[:,columns]
    @test complex_oo ≈ vec(active * active')

    real_store = [sin(0.17 * i) + cos(0.11 * i) for i = 1:(sr_opt_size * total_samples)]
    real_oo = fill(999.0, sr_opt_size * sr_opt_size)
    MVMCOptimizers.finalize_oo_store_real!(
        real_oo,
        real_store,
        sr_opt_size,
        sample_size;
        nsrcg = false,
        threaded = false,
        sample_start = sample_start,
    )

    expected_real = fill(0.0, sr_opt_size * sr_opt_size)
    for i = 1:sr_opt_size
        for j = 1:sr_opt_size
            sum_val = 0.0
            for s = sample_start:(sample_start + sample_size - 1)
                sum_val += real_store[i+s*sr_opt_size] * real_store[j+s*sr_opt_size]
            end
            expected_real[(i-1)+sr_opt_size*(j-1)+1] = sum_val
        end
    end
    @test real_oo ≈ expected_real

    empty_complex = fill(1.0 + 0.0im, size_2 * size_2)
    MVMCOptimizers.finalize_oo_store!(
        empty_complex,
        complex_store,
        sr_opt_size,
        0;
        nsrcg = false,
        threaded = false,
        sample_start = total_samples,
    )
    @test all(iszero, empty_complex)

    empty_real = fill(1.0, sr_opt_size * sr_opt_size)
    MVMCOptimizers.finalize_oo_store_real!(
        empty_real,
        real_store,
        sr_opt_size,
        0;
        nsrcg = false,
        threaded = false,
        sample_start = total_samples,
    )
    @test all(iszero, empty_real)
end

@testset "unit/vmc_main_cal: complex stored derivatives agree with direct SR" begin
    # Sample zero is outside this rank's slice. The unused final column
    # and the space after the OO matrix must also remain untouched.
    n = 3
    samples = ComplexF64[1 1; 0 0; 3+4im -2im; 2-im 3; -im 4im; 2 1+im]
    weights = (0.25, 2.25)
    stored = fill(ComplexF64(NaN), 2n * 4)
    oo = fill(ComplexF64(-21), (2n)^2 + 1)
    direct = zeros(ComplexF64, (2n)^2)
    ho, ho_direct = zeros(ComplexF64, 2n), zeros(ComplexF64, 2n)
    for s in 1:2
        deriv = samples[:,s]
        energy = ComplexF64(s, -1)
        MVMCOptimizers.calculate_oo!(direct, ho_direct, deriv, weights[s], energy, n)
        MVMCOptimizers.calculate_oo_store!(oo, ho, stored, deriv, weights[s], energy, s, n)
    end
    MVMCOptimizers.finalize_oo_store!(oo, stored, n, 2; sample_start=1)
    @test ho ≈ ho_direct
    @test oo[3] ≈ 0.75 - 3.5im
    @test oo[1:end-1] ≈ direct
    @test oo[end] == -21
    @test all(isnan, stored[1:2n])
    @test all(isnan, stored[end-2n+1:end])
end

@testset "unit/vmc_main_cal: SR-CG reweights both stored moments" begin
    M = MVMCOptimizers
    n = 67
    for complex_mode in (false, true), variant in (1, 2), threaded in ("0", "1")
        withenv("JULIA_MVMC_INNER_THREADS" => threaded) do
            rows = complex_mode ? 2n : n
            sr = M.SROptData(n, 6, complex_mode)
            oo = complex_mode ? sr.sr_opt_oo : sr.sr_opt_oo_real
            store = complex_mode ? sr.sr_opt_o_store : sr.sr_opt_o_store_real
            fill!(store, NaN)
            fill!(oo, -1)
            params = ModParaParameters(; nsrcg=variant, reweight=1)
            weights = (0.25, 2.25, 0.0, 1.0)
            mean = zeros(eltype(oo), rows)
            diagonal = zeros(rows)
            for (sample, w) in enumerate(weights)
                deriv = [complex(sin(sample * i), cos(i + sample)) for i in 1:2n]
                deriv[1] = 1
                M._accumulate_sr_sample!(sr, deriv, w, 1.0 + 0.0im, sample, n,
                                         complex_mode, true, false)
                o = complex_mode ? deriv : real.(deriv[1:2:end])
                mean .+= w .* o
                diagonal .+= w .* abs2.(o)
            end
            M._finish_sr_samples!(sr, n, 1, length(weights), complex_mode, params)
            @test oo[1] == sum(weights)
            @test oo[1:rows] ≈ mean
            @test oo[rows+1:2rows] ≈ diagonal
            @test all(==(-1), oo[2rows+1:end])
            M._finish_sr_samples!(sr, n, 6, 0, complex_mode, params)
            @test all(iszero, oo[1:2rows])
        end
    end
end

@testset "unit/vmc_main_cal: threaded OO/store inner loops match sequential" begin
    sr_opt_size = 40
    size_2 = 2 * sr_opt_size
    w = 0.375
    e = 1.1 - 0.25im

    sr_opt_o = ComplexF64[
        ComplexF64(sin(0.17 * i), cos(0.11 * i))
        for i = 1:size_2
    ]

    oo_seq = fill(0.2 + 0.1im, size_2 * size_2)
    ho_seq = fill(-0.3 + 0.4im, size_2)
    oo_thr = copy(oo_seq)
    ho_thr = copy(ho_seq)

    MVMCOptimizers.calculate_oo!(
        oo_seq,
        ho_seq,
        sr_opt_o,
        w,
        e,
        sr_opt_size;
        threaded = false,
    )
    MVMCOptimizers.calculate_oo!(
        oo_thr,
        ho_thr,
        sr_opt_o,
        w,
        e,
        sr_opt_size;
        threaded = true,
    )
    @test oo_thr == oo_seq
    @test ho_thr == ho_seq

    sr_opt_o_real = [sin(0.13 * i) for i = 1:sr_opt_size]
    oo_real_seq = fill(0.2, sr_opt_size * sr_opt_size)
    ho_real_seq = fill(-0.3, sr_opt_size)
    oo_real_thr = copy(oo_real_seq)
    ho_real_thr = copy(ho_real_seq)
    MVMCOptimizers.calculate_oo_real!(
        oo_real_seq,
        ho_real_seq,
        sr_opt_o_real,
        w,
        real(e),
        sr_opt_size;
        threaded = false,
    )
    MVMCOptimizers.calculate_oo_real!(
        oo_real_thr,
        ho_real_thr,
        sr_opt_o_real,
        w,
        real(e),
        sr_opt_size;
        threaded = true,
    )
    @test oo_real_thr == oo_real_seq
    @test ho_real_thr == ho_real_seq

    n_samples = 5
    sample = 2
    store_seq = fill(0.0 + 0.0im, size_2 * n_samples)
    store_thr = copy(store_seq)
    ho_store_seq = fill(0.1 - 0.2im, size_2)
    ho_store_thr = copy(ho_store_seq)
    dummy_oo = ComplexF64[]
    MVMCOptimizers.calculate_oo_store!(
        dummy_oo,
        ho_store_seq,
        store_seq,
        sr_opt_o,
        w,
        e,
        sample,
        sr_opt_size;
        threaded = false,
    )
    MVMCOptimizers.calculate_oo_store!(
        dummy_oo,
        ho_store_thr,
        store_thr,
        sr_opt_o,
        w,
        e,
        sample,
        sr_opt_size;
        threaded = true,
    )
    @test store_thr == store_seq
    @test ho_store_thr == ho_store_seq

    final_seq = fill(0.0 + 0.0im, size_2 * size_2)
    final_thr = copy(final_seq)
    full_store = ComplexF64[
        ComplexF64(sin(0.07 * i), cos(0.05 * i))
        for i = 1:(size_2 * n_samples)
    ]
    MVMCOptimizers.finalize_oo_store!(
        final_seq,
        full_store,
        sr_opt_size,
        n_samples;
        threaded = false,
    )
    MVMCOptimizers.finalize_oo_store!(
        final_thr,
        full_store,
        sr_opt_size,
        n_samples;
        threaded = true,
    )
    @test final_thr == final_seq
end

@testset "Stored real SR follows C DGEMM for nearly constant samples" begin
    n, samples = 55, 73
    store = [1.0 + (i % 11) * 2.0^-26 + (j % 3) * eps(1.0)
             for i in 1:n, j in 1:samples]
    expected = zeros(n, n)
    BLAS.gemm!('N', 'T', 1.0, store, store, 0.0, expected)
    padded = [fill(NaN, n); vec(store); fill(NaN, n)]
    overlap = zeros(n^2)
    MVMCOptimizers.finalize_oo_store_real!(overlap, padded, n, samples; sample_start = 1)
    @test overlap == vec(expected)
end

@testset "Real transfer accumulation keeps the diagonal and combines shared indices" begin
    M = MVMCOptimizers
    big = 2.0^54
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite = 2, nelec = 1)
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1]
    data.coulomb_intra_terms = [MVMCExpertModeParsers.CoulombIntraTerm(0, big)]
    data.transfer_terms = [
        TransferTerm(0, 0, ComplexF64(big), :up),
        TransferTerm(0, 0, -1.0 + 0im, :down),
    ]
    state = M.VMCOptimizationState(2, 1, 0, 0, 1, 1, false, false)
    # (big - big) + 1 retains the unit transfer. Adding the diagonal to
    # the independently accumulated transfer terms would lose it.
    for scratch in (nothing, M.VMCMainCalScratch(state))
        energy = M.calculate_hamiltonian(
            1.0 + 0im, [0, 0], [0, -1, 0, -1], [1, 0, 1, 0], Int[], data, state;
            all_complex = false, main_cal_scratch = scratch,
        )
        @test energy == 1.0
    end

    data.modpara = ModParaParameters(nsite = 4, nelec = 2)
    data.n_gutzwiller_idx = 1
    data.gutzwiller_idx = zeros(Int, 4)
    data.gutzwiller_terms = [GutzwillerTerm(0, 0.25 + 0im, false)]
    data.n_jastrow_idx = 2
    data.jastrow_idx = [-1 0 1 1; 0 -1 0 1; 1 0 -1 1; 1 1 1 -1]
    data.jastrow_terms = [
        JastrowTerm(0, 1, ComplexF64(big), false),
        JastrowTerm(0, 2, 0.0 + 0im, false),
    ]
    # One hop 0 -> 1. Pairs (0,1) and (1,2) make opposite contributions
    # to class 0 and cancel before the weight is applied.
    num = [0, 1, 1, 0, 0, 1, 1, 0]
    scratch = M.VMCMainCalScratch(M.VMCOptimizationState(4, 2, 3, 3, 1, 1, false, false))
    @test M._prepare_calh1_direct_projection_cache!(scratch, data)
    @test length(scratch.calh1_projection_values) == 3
    for cache in (nothing, scratch)
        delta = fill(99, 3)
        @test M.calh1_proj_ratio_no_dh_after_move(0, 1, num, data, cache, delta) ≈ exp(0.25)
        @test delta == [1, 0, -1]
    end
    # Missing entries use -1. Do not spill into the preceding layer.
    data.jastrow_idx[1, 2] = -1
    data.gutzwiller_idx[2] = -1
    delta = zeros(Int, 3)
    M.update_proj_cnt!(0, 1, 0, delta, delta, num, data)
    @test delta == [0, 1, -1]
end
