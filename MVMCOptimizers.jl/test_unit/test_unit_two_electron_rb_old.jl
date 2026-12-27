using Test
using LinearAlgebra
using Random
using MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters

# C mVMC 1.4.0 pfupdate_two_real.c:230 (upstream #100): the two-electron update
# reads mOld_ab = sltE[rsaOld][rsbOld] with rsbOld = rbOld + t*Nsite. 1.3.0 used
# raOld, i.e. the diagonal element sltE[rsaOld][raOld + t*Nsite] for s == t.
# The element cancels mathematically, so the check poisons the 1.3.0 element
# with NaN (it is read nowhere else for this move) after the old inverse is
# formed: the 1.4.0 update must stay finite and match the explicit new inverse.
@testset "unit/two-electron real update reads the old b-site (C 1.4.0 rbOld)" begin
    nsite, ne = 4, 2
    n2, nsz = 2nsite, 2ne
    pos(idx) = [idx[k] + (k > ne ? nsite : 0) for k = 1:nsz] .+ 1
    rng = MersenneTwister(20261106)
    A = randn(rng, n2, n2)
    F = A - A'
    old = [0, 1, 0, 2]       # up 0,1; down 0,2
    new = [2, 3, 0, 2]       # up 0 -> 2 (ma=0) and 1 -> 3 (mb=1), s = t = 0
    Mold = F[pos(old), pos(old)]
    Mnew = F[pos(new), pos(new)]
    Fpoison = copy(F)
    Fpoison[1, 1] = NaN      # sltE[raOld][raOld]: the element 1.3.0 read
    for (fill_f, label) in ((F, "plain"), (Fpoison, "1.3.0 element poisoned"))
        data = ExpertModeData()
        data.modpara = ModParaParameters(nsite = nsite, nelec = ne)
        state = MVMCOptimizers.VMCOptimizationState(nsite, ne, 0, 1, 1, 1, false, false)
        sm = state.slater_matrix
        resize!(sm.slater_elm_real, n2 * n2)
        resize!(sm.inv_m_real, nsz * nsz)
        resize!(sm.pf_m_real, 1)
        for i = 1:n2, j = 1:n2
            sm.slater_elm_real[(i-1)*n2+j] = fill_f[i, j]   # C row-major
        end
        Mi = inv(Mold)
        for i = 1:nsz, j = 1:nsz
            sm.inv_m_real[(i-1)*nsz+j] = Mi[i, j]
        end
        sm.pf_m_real[1] = 1.0
        # Proposal rows are reusable in the sampler, but a measurement
        # must not touch them. Poison all scratch before each transition.
        work = state.workspace
        spins = [0, 0, 1, 1]
        for (proposal, args) in (
            (MVMCOptimizers.calculate_new_pf_m_two2_real!, (new,)),
            (MVMCOptimizers.calculate_new_pf_m_two2_fsz_real!, (new, spins)),
        )
            shared, private = zeros(1), zeros(1)
            rows = MVMCOptimizers._exchange_rows_real(work, nsz)
            foreach(row -> fill!(row, NaN), rows)
            proposal(0, 0, 1, 0, private, args..., 1, 2, data, state)
            @test all(row -> all(isnan, row), rows)
            proposal(0, 0, 1, 0, shared, args..., 1, 2, data, state, work)
            @test shared == private
        end
        foreach(row -> fill!(row, NaN), MVMCOptimizers._exchange_work_real(work, nsz))
        fsz = deepcopy(state)
        MVMCOptimizers.update_m_all_two_fsz_real!(0, 0, 1, 0, 0, 1, new, spins, 1, 2, data, fsz)
        MVMCOptimizers.update_m_all_two_real!(0, 0, 1, 0, 0, 1, new, 1, 2, data, state)
        updated = permutedims(reshape(copy(sm.inv_m_real), nsz, nsz))
        @test all(isfinite, updated)
        @test isfinite(sm.pf_m_real[1])
        # Rank-2 update of a 4x4 inverse with O(1) entries: 64 eps * cond budget.
        exact = inv(Mnew)
        budget = 64 * eps(Float64) * cond(Mold) * cond(Mnew)
        fsz_inv = transpose(reshape(fsz.slater_matrix.inv_m_real, nsz, nsz))
        @test maximum(abs.(fsz_inv - exact)) <= budget * maximum(abs.(exact))
        @test isapprox(fsz.slater_matrix.pf_m_real[1], sm.pf_m_real[1]; rtol=budget)
        @test maximum(abs.(updated - exact)) <= budget * maximum(abs.(exact))
        # |Pf(Mnew)/Pf(Mold)| = sqrt(|det(Mnew)/det(Mold)|)
        @test isapprox(abs(sm.pf_m_real[1]), sqrt(abs(det(Mnew) / det(Mold))); rtol = budget)
    end
end

@testset "Real pair proposal and accepted update retain their C reduction orders" begin
    M = MVMCOptimizers
    # Row-major skew test data, independent of the local BLAS inverse.
    # The two C kernels reduce the outer product in different orders.
    rows(n, shift, period, scale) = [
        (i-j) * (mod(i+j+shift, period)+1) / scale for i in 1:n for j in 1:n
    ]
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite = 7, nelec = 3)
    sites = [2, 1, 6, 1, 3, 4]
    spins = [0, 0, 0, 1, 1, 1]
    for general in (false, true)
        state = M.VMCOptimizationState(7, 3, 0, 1, 1, 1, false, general)
        sm = state.slater_matrix
        sm.inv_m_real[1:36] .= rows(6, 1, 7, 13)
        sm.slater_elm_real .= rows(14, 3, 11, 17)
        sm.pf_m_real[1] = 0.75
        trial = zeros(1)
        if general
            M.calculate_new_pf_m_two2_fsz_real!(0, 0, 5, 1, trial, sites, spins, 1, 2, data, state)
            M.update_m_all_two_fsz_real!(0, 0, 5, 1, 0, 5, sites, spins, 1, 2, data, state)
        else
            M.calculate_new_pf_m_two2_real!(0, 0, 2, 1, trial, sites, 1, 2, data, state)
            M.update_m_all_two_real!(0, 0, 2, 1, 0, 5, sites, 1, 2, data, state)
        end
        # mVMC 1.5.0, GCC/OpenMP, FMA disabled.
        @test trial[1] == 0x1.8ddc73c0d4598p-2
        @test sm.pf_m_real[1] == 0x1.8ddc73c0d44d8p-2
        @test sm.inv_m_real[6] == -0x1.7c1ff8e088a5ep+0
        @test sm.inv_m_real[9] == 0x1.1680e4edf399ep-2
    end
end
