using MVMCOptimizers
using Test

@testset "Grand canonical estimator team" begin
    M = MVMCOptimizers
    for value in ("", "0")
        withenv("MVMC_GC_OMP_AUDIT"=>value, "JULIA_MVMC_INNER_THREADS"=>"0") do
            @test M.gc_thread_work() === nothing
        end
    end
    mktempdir() do dir
        src = joinpath(@__DIR__, "reference", "mvmc150", "gc", "SpinProjection", "inputs")
        input = joinpath(dir, "input")
        cp(src, input)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), r"NVMCWarmUp +\d+"=>"NVMCWarmUp 8",
                              r"NVMCSample +\d+"=>"NVMCSample 48"))
        for enabled in ("0", "1")
            withenv("MVMC_GC_OMP_AUDIT"=>"1", "JULIA_MVMC_INNER_THREADS"=>enabled) do
                team = M.gc_thread_work()
                nt = M.gc_capacity(team)
                if Threads.threadid() == 1 && ccall(:jl_in_threaded_region, Cint, ()) == 0
                    @test nt == (enabled == "1" ? Threads.nthreads() : 1)
                end
                list = joinpath(input, "namelist.def")
                opt_para = joinpath(input, "initial.def")
                output_dir = joinpath(dir, enabled)
                log = joinpath(dir, "log-$enabled")
                open(log, "w") do io
                    redirect_stdout(io) do
                        run_phys_cal_from_namelist(list; mode=:cmp, opt_para, output_dir)
                    end
                end
                lines = readlines(log)
                @test any(startswith("GC component stats: thread_capacity=$nt "), lines)
                audits = filter(startswith("GC OMP audit: world_rank=0 "), lines)
                @test length(audits) == 2
                @test endswith(last(audits), "path=cofactor team_min=0 team_max=0 workers=0 work=0")
                active = min(64, nt)
                @test occursin("path=green team_min=$nt team_max=$nt workers=$active ", first(audits))
                # 64 one-body, 36 two-body and 8 anomalous terms per distinct visit.
                work = parse(Int, last(split(first(audits), '=')))
                @test 0 < work <= 108*48 && iszero(work%108)

                # Compare every entry of the triangular scratch table with
                # sequential minors, including a vanishing projection.
                n = 8
                a = ComplexF64[complex(i^2-j, i*j^2) for i in 1:n, j in 1:n]
                skew = a - transpose(a)
                skew[:,end] .= 0
                skew[end,:] .= 0
                cache = (; matrix=similar(a), pivots=zeros(Int, n), slater=vec(skew))
                idx = collect(0:n-1)
                table = fill(ComplexF64(NaN), n, n)
                for m in 4:2:n
                    M.gc_minor_table!(table, cache, idx, m, 1, n÷2, team)
                    for j in 2:m, i in 1:j-1
                        @test table[i,j] == M.gc_cofactor!(cache, idx, m, i, j, 1, n÷2)
                    end
                end
                @test sum(team.counts[2,:]) == 6+15+28
                @test count(!iszero, team.counts[2,:]) == min(nt, 28)
            end
        end
        for tag in ("NBodyG", "anomalousg", "cisajs", "cisajscktalt", "out", "var")
            file = "zvo_$(tag)_001.dat"
            @test read(joinpath(dir, "0", file)) == read(joinpath(dir, "1", file))
        end
    end
end

@testset "Grand canonical workers share only the measured inverse" begin
    M = MVMCOptimizers
    data = (; modpara=(; nsite=9), qp_weights=(; qp_full_weight=ComplexF64[1]),
            nbody_g=(), nbody_inter_all=())
    g = M.GCGreen(UInt64, data, Int[])
    h = M.GCGreen(UInt64, data, Int[], g)
    @test g.updates.inverse === h.updates.inverse
    @test g.updates.pf === h.updates.pf
    @test g.updates.trial !== h.updates.trial
    @test g.updates.original !== h.updates.original
    @test g.small !== h.small
    a = zeros(ComplexF64, 18, 18)
    a[1,2] = a[3,4] = 2.0im
    slater = vec(a - transpose(a))
    make_cache(green) = (; green, data, slater, backflow=nothing, stats=M.GCComponentStats(),
                         matrix=similar(a), pivots=zeros(Int, 18))
    workers = [make_cache(g), make_cache(h)]
    for mask in UInt64[15, 15, 0, 3]
        M.gc_share_anchor!(workers, mask)
        @test g.anchor == h.anchor == mask
        @test g.updates.ip == h.updates.ip
        @test abs(h.updates.ip) == 2^(count_ones(mask)÷2)
    end
    @test first(workers).stats.rebuild == 3
    @test last(workers).stats.rebuild == 0
end
