using Test, LinearAlgebra, MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters, QuantumProjectionWeights

@testset "mVMC #188 full skew factorization" begin
    M = MVMCOptimizers
    idx, spins = [0,1,0,1], [0,0,1,1]
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite=2, nelec=2)
    data.qp_weights = QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1]
    for T in (Float64, ComplexF64)
        real_mode = T === Float64
        factor! = real_mode ? M._ordinary_dsktf2_c_order! : M._ordinary_zsktf2_c_order!
        child! = real_mode ? M.calculate_m_all_child_real! : M.calculate_m_all_child_fcmp!
        fsz! = real_mode ? M.calculate_m_all_fsz_real! : M.calculate_m_all_fsz!
        state = M.VMCOptimizationState(2, 2, 0, 0, 1, 1, !real_mode, true)
        sm = state.slater_matrix
        slater = real_mode ? sm.slater_elm_real : sm.slater_elm
        pf = real_mode ? sm.pf_m_real : sm.pf_m
        inverse = real_mode ? sm.inv_m_real : sm.inv_m
        b = real_mode ? 3.0 : 3.0 + 4.0im
        # INFO=2 identifies the link between independent pairs. The first
        # pair can still be singular, or too small for a finite inverse.
        for a in (2.0, 0.0, nextfloat(0.0))
            A = T[0 a 0 0; -a 0 0 0; 0 0 0 b; 0 0 -b 0]
            piv = zeros(Int32,4)
            @test factor!(copy(A), piv) == 2
            slater[1:16] .= vec(transpose(A))
            mat, p = zeros(T,4,4), Ref(T(17))
            info = child!(idx, slater, mat, p, similar(mat), piv, zeros(T,4), similar(mat), 2, 4)
            fill!(pf, 17)
            fill!(inverse, 19)
            status = fsz!(idx, spins, 1, 2, data, state)
            projected = zeros(T,1)
            M._full_pfaffians!(projected, similar(mat), slater, piv, idx, 2)
            @test projected[1] == a*b
            if real_mode
                result = M._lanczos_pfaffians_real!(idx, data, state, projected)
                @test result == (iszero(a) ? 2 : 0)
                @test projected[1] == a*b
            else
                cache = M.GrandCanonicalCache(UInt, data, state)
                @test first(M.gc_amplitude!(cache, UInt(15))) == a*b
                if a == 2.0
                    @test M.gc_inverse_component!(cache, collect(0:3), 4, 1, 2,
                                                  similar(mat), zeros(T,4)) == a*b
                end
            end
            if a == 2.0
                @test info == status == 0
                @test p[] == pf[1] == a*b
                @test transpose(mat)*A ≈ I
                @test transpose(reshape(inverse[1:16],4,4))*A ≈ I
            else
                @test info == status == (iszero(a) ? 2 : 1)
                @test p[] == pf[1] == 17
                @test all(==(19), inverse)
            end
        end
        # A small overall scale is not evidence of singularity.
        tiny = 1e-20
        A = T[0 tiny 0 0; -tiny 0 0 0; 0 0 0 tiny; 0 0 -tiny 0]
        mat, p = similar(A), Ref(T(17))
        @test child!(idx, vec(copy(transpose(A))), mat, p, similar(mat),
                     zeros(Int32,4), zeros(T,4), similar(mat), 2, 4) == 0
        @test p[] ≈ tiny^2
        @test transpose(mat)*A ≈ I
    end
end

@testset "Initial configuration screening across projections" begin
    M = MVMCOptimizers
    idx = [0, 1, 0, 1]
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite=2, nelec=2)
    state = M.VMCOptimizationState(2, 2, 0, 0, 2, 1, false, false)
    sm = state.slater_matrix
    first_plane = ComplexF64[0 1 2 3; -1 0 4 5; -2 -4 0 6; -3 -5 -6 0]
    @test M._ordinary_zsktf2_c_order!(copy(first_plane), zeros(Int32,4)) == 0
    sm.slater_elm[1:16] .= vec(transpose(first_plane))
    for a in (2.0, 0.0, nextfloat(0.0))
        # The second plane reports a zero link between pairs. A tiny paired
        # pivot can still overflow the inverse even when the Pfaffian is finite.
        second_plane = ComplexF64[0 a 0 0; -a 0 0 0; 0 0 0 3; 0 0 -3 0]
        sm.slater_elm[17:32] .= vec(transpose(second_plane))
        fill!(sm.pf_m, 17)
        fill!(sm.inv_m, 19)
        status = M.calculate_m_all_fcmp!(idx, 1, 3, data, state; check_only=true)
        @test all(==(17), sm.pf_m)
        @test all(==(19), sm.inv_m)
        @test status == M.calculate_m_all_fcmp!(idx, 1, 3, data, state)
        @test status == (a == 2 ? 0 : iszero(a) ? 2 : 1)
        if status == 0
            @test transpose(reshape(sm.inv_m[1:16],4,4))*first_plane ≈ I
            @test transpose(reshape(sm.inv_m[17:32],4,4))*second_plane ≈ I
        end
    end
end

@testset "FSZ and antiparallel full factorizations agree in the same label order" begin
    M = MVMCOptimizers
    for T in (Float64, ComplexF64), n in (2, 3, 5, 9)
        data = ExpertModeData()
        data.modpara = ModParaParameters(nsite=n, nelec=n)
        real_mode = T === Float64
        child! = real_mode ? M.calculate_m_all_child_real! : M.calculate_m_all_child_fcmp!
        fsz! = real_mode ? M.calculate_m_all_fsz_real! : M.calculate_m_all_fsz!
        state = M.VMCOptimizationState(n, n, 0, 0, 2, 1, !real_mode, true)
        sm = state.slater_matrix
        slater = real_mode ? sm.slater_elm_real : sm.slater_elm
        pf = real_mode ? sm.pf_m_real : sm.pf_m
        inverse = real_mode ? sm.inv_m_real : sm.inv_m
        fill!(pf, 13)
        fill!(inverse, 17)
        idx = [collect(0:n-1); collect(n-1:-1:0)]
        spins = [zeros(Int,n); ones(Int,n)]
        z = real_mode ? 0.0 : 0.37im
        A = [sin(i*j + j) + z*cos(2i - j*j) for i in 1:2n, j in 1:2n]
        plane = vec(copy(transpose(A - transpose(A))))
        slater[4n^2+1:8n^2] .= plane
        mat, p = similar(A), Ref(zero(T))
        @test child!(idx, plane, mat, p, similar(mat), zeros(Int32,2n), zeros(T,2n),
                     similar(mat), n, 2n) == 0
        @test fsz!(idx, spins, 2, 3, data, state) == 0
        @test pf[1:2] == [13, p[]]
        @test all(==(17), @view inverse[1:4n^2])
        @test inverse[4n^2+1:8n^2] == vec(mat)
    end
end
