using Test
using MVMCOptimizers
using MVMCExpertModeParsers
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters,
    ChargeRBMHiddenLayerTerm, SpinRBMHiddenLayerTerm, GeneralRBMHiddenLayerTerm,
    ChargeRBMPhysHiddenTerm, SpinRBMPhysHiddenTerm, GeneralRBMPhysHiddenTerm

@testset "RBM counter: sum couplings before adding hidden bias" begin
    # C MakeRBMCnt (rbm.c:251-283) starts ctmp at zero, sums each
    # hidden neuron's couplings, then adds ctmp to its bias exactly once.
    # These binary-exact inputs distinguish that algorithm from accumulating
    # into the bias: (1 + 2^54) - 2^54 loses the bias; 1 + (2^54 - 2^54) does not.
    for family in (:charge, :spin, :general), complex in (false, true)
        data = ExpertModeData()
        data.modpara = ModParaParameters(nsite = 2)
        bias = ComplexF64(1, complex ? 2 : 0)
        large = ComplexF64(2.0^54, complex ? 2.0^55 : 0)
        if family == :charge
            data.charge_rbm_hidden_layer_terms = [ChargeRBMHiddenLayerTerm(0, bias, complex, 0)]
            data.charge_rbm_phys_hidden_terms = [
                ChargeRBMPhysHiddenTerm(0, 0, large, complex, 0),
                ChargeRBMPhysHiddenTerm(1, 0, -large, complex, 1),
            ]
            occupation = [1, 1, 1, 1]
        elseif family == :spin
            data.spin_rbm_hidden_layer_terms = [SpinRBMHiddenLayerTerm(0, bias, complex, 0)]
            data.spin_rbm_phys_hidden_terms = [
                SpinRBMPhysHiddenTerm(0, 0, large, complex, 0),
                SpinRBMPhysHiddenTerm(1, 0, -large, complex, 1),
            ]
            occupation = [1, 1, 0, 0]
        else
            data.general_rbm_hidden_layer_terms = [GeneralRBMHiddenLayerTerm(0, bias, complex, 0)]
            data.general_rbm_phys_hidden_terms = [
                GeneralRBMPhysHiddenTerm(0, 0, 0, large, complex, 0),
                GeneralRBMPhysHiddenTerm(1, 0, 0, -large, complex, 1),
                GeneralRBMPhysHiddenTerm(0, 1, 0, 0.0 + 0.0im, complex, 2),
                GeneralRBMPhysHiddenTerm(1, 1, 0, 0.0 + 0.0im, complex, 3),
            ]
            occupation = [1, 1, 0, 0]
        end
        before = deepcopy(data)
        @test MVMCOptimizers.make_rbm_cnt(occupation, data) == [bias]
        # Counter construction must not rewrite parameter inputs.
        hidden = Symbol(family, :_rbm_hidden_layer_terms)
        coupling = Symbol(family, :_rbm_phys_hidden_terms)
        @test getproperty(data, hidden)[1].value == getproperty(before, hidden)[1].value
        @test [t.value for t in getproperty(data, coupling)] ==
              [t.value for t in getproperty(before, coupling)]
    end
end

@testset "RBM fields follow site and hop order, independent of file order" begin
    d = ExpertModeData()
    d.modpara = ModParaParameters(nsite = 3, nneuron_charge = 1)
    big = ComplexF64(2.0^54)
    d.charge_rbm_phys_hidden_terms = [
        ChargeRBMPhysHiddenTerm(2, 0, 1.0 + 0im, false, 2),
        ChargeRBMPhysHiddenTerm(0, 0, big, false, 0),
        ChargeRBMPhysHiddenTerm(1, 0, -big, false, 1),
    ]
    plan = MVMCOptimizers.RBMPlan(d)
    @test MVMCOptimizers.make_rbm_cnt(ones(Int, 6), plan) == [1.0]
    for spin = 0:1
        counts = [big]
        new = similar(counts)
        MVMCOptimizers.update_rbm_cnt_hopping!(new, counts, 0, 2, spin, plan)
        @test new == [1.0]
        @test counts == [big]
        MVMCOptimizers.update_rbm_cnt_hopping!(counts, counts, 0, 2, spin, plan)
        @test counts == new
    end
end

@testset "Retain accepted RBM fields for measurements and concurrent probes" begin
    d = ExpertModeData()
    d.modpara = ModParaParameters(nsite = 2, nelec = 1, nneuron_spin = 1, reweight = 1)
    d.spin_rbm_hidden_layer_terms = [SpinRBMHiddenLayerTerm(0, 0.5 + 0im, false, 0)]
    d.spin_rbm_phys_hidden_terms = [
        SpinRBMPhysHiddenTerm(1, 0, 0.25 + 0im, false, 1),
        SpinRBMPhysHiddenTerm(0, 0, 0.125 + 0im, false, 0),
    ]
    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 3, 1, 2, false, false)
    plan = MVMCOptimizers.prepare_rbm_samples!(state, d, 2)
    rbm = state.rbm
    num = [1, 0, 0, 1]
    @test MVMCOptimizers.make_rbm_cnt(num, plan) == [0.375]
    # Two visits to one configuration with different accumulated fields.
    for (sample, field) in enumerate((0.75, 0.625))
        x = ComplexF64[field]
        MVMCOptimizers._save_sample!(sample - 1, log(2.0), [0, 1], [0, -1, -1, 0],
                                     num, Int[], d, state, x)
        x[1] = 0
        @test rbm.saved[1,sample] == field
        @test state.electron_config.log_sampling_weight[sample] ≈ 2log(2cosh(field))
        @test MVMCOptimizers.sample_reweight(state, sample - 1, 4.0, Int[], num, d) ≈ 4
    end
    rbm.occupation = num
    rbm.current .= rbm.saved[:,1]
    probes = [Threads.@spawn(MVMCOptimizers.proj_rbm_ratio(
        Int[], Int[], 1 .- num, num, d, rbm, ((1, 0, 1), (0, 1, 0)),
    )) for _ in 1:8]
    @test all(t -> fetch(t) ≈ cosh(1.0) / cosh(0.75), probes)
    @test rbm.current == [0.75]
    # A different occupation buffer is independent of the active sample.
    @test MVMCOptimizers.proj_rbm_ratio(
        Int[], Int[], 1 .- num, copy(num), d, rbm, ((1, 0, 1), (0, 1, 0)),
    ) ≈ cosh(0.625) / cosh(0.375)
    d.spin_rbm_hidden_layer_terms[1].value = 0.25
    new = MVMCOptimizers.prepare_rbm_samples!(state, d, 2)
    @test state.rbm.saved === rbm.saved
    @test state.rbm.occupation === nothing
    @test MVMCOptimizers.make_rbm_cnt(num, new) == [0.125]
    @test MVMCOptimizers.make_rbm_cnt(num, plan) == [0.375]
    @test MVMCOptimizers.prepare_rbm_samples!(state, ExpertModeData(), 2) === nothing
    @test state.rbm === nothing
end
