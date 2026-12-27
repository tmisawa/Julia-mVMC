using Test
using MVMCOptimizers

# Four-site ED fixtures from the upstream second-step tests. Force a
# vanishing determinant by making two rows dependent on selected columns.
function lanczos2_audit_input(dir, exchange, mode)
    list = joinpath(dir, "namelist.def")
    write(list, "ModPara modpara.def\n")
    modpara = """
    --------------------
    Model_Parameters 0
    --------------------
    VMC_Cal_Parameters
    --------------------
    CDataFileHead zvo
    CParaFileHead zqp
    --------------------
    NVMCCalMode 1
    NLanczosMode 1
    NLanczosStep 2
    NLanczosSupportMode $(Int(exchange))
    NDataIdxStart 1
    NDataQtySmp 1
    Nsite 4
    Ncond $(exchange ? 0 : 4)
    2Sz 0
    NSPGaussLeg 1
    NSPStot 0
    NMPTrans $(exchange ? 1 : 4)
    NSROptItrStep 1
    NSROptItrSmp 1
    NVMCWarmUp 32
    NVMCInterval 1
    NVMCSample $(exchange ? 512 : 256)
    NExUpdatePath $(exchange ? 2 : 0)
    RndSeed 2468
    NSplitSize 1
    NStore 1
    NSRCG 0
    """
    write(joinpath(dir, "modpara.def"), modpara)
    function definition(key, label, count, rows; complex_flag=nothing)
        open(list, "a") do io
            println(io, "$key $key.def")
        end
        open(joinpath(dir, "$key.def"), "w") do io
            println(io, "====================\n$label $count")
            println(io, complex_flag === nothing ? "====================" : "ComplexType $complex_flag")
            println(io, "====================\n====================")
            for row in rows
                println(io, row)
            end
        end
    end
    definition("LocSpin", "NlocalSpin", exchange ? 4 : 0, ["$i $(Int(exchange))" for i in 0:3])
    rows = ["$i $j $(4i+j) 1" for i in 0:3 for j in 0:3]
    append!(rows, ["$i 1" for i in 0:15])
    definition("Orbital", "NOrbitalIdx", 16, rows; complex_flag=Int(mode == :cmp))
    q = exchange ? 1 : 4
    rows = ["$i $((-1)^i) 0" for i in 0:q-1]
    append!(rows, ["$i $j $((i+j)%4) 1" for i in 0:q-1 for j in 0:3])
    definition("TransSym", "NQPTrans", q, rows)
    initial = zeros(6)
    if exchange
        definition("Trans", "NTransfer", 0, String[])
        bonds = ["0 1", "1 2", "2 3", "3 0", "0 2"]
        for (tag, coeff) in (("Exchange", [-0.47,-0.63,-0.38,-0.56,0.17]),
                             ("Hund", [0.31,-0.27,0.43,0.19,-0.11]))
            definition(tag, "N$tag", 5, ["$b $v" for (b,v) in zip(bonds, coeff)])
        end
    else
        trans = ["$i $s $j $s 1 0" for x in 0:3 for (i,j) in (((x+1)%4,x),(x,(x+1)%4)) for s in 0:1]
        push!(trans, "0 0 0 0 0.17 0")
        definition("Trans", "NTransfer", 17, trans)
        definition("CoulombIntra", "NCoulombIntra", 4, ["$i $(0.35*(i+1))" for i in 0:3])
        definition("Gutzwiller", "NGutzwillerIdx", 1,
                   ["0 0","1 0","2 0","3 0","0 0"]; complex_flag=0)
        append!(initial, [-0.43, 0, 0])
    end
    f = [sin(0.37*i*(j+1)) + 0.3*cos(0.19*(i+1)*j) +
         (mode == :cmp ? 0.2im*cos(0.23*(i+1)*j) : 0.0) for i in 1:4, j in 1:4]
    j = exchange ? 3 : 1
    f[2,j+1] = f[2,j]*f[1,j+1]/f[1,j]
    for x in transpose(f)
        append!(initial, (real(x), imag(x), 0.0))
    end
    opt_para = joinpath(dir, "initial.def")
    write(opt_para, join(initial, " "), "\n")
    return list, opt_para
end

@testset "Lanczos2 projected contractions and Heisenberg paths" begin
    for (exchange, mode, report) in (
        (false, :real, "calHCA guard audit: real direct=5634 zero_component=636"),
        (false, :cmp, "calHCA guard audit: complex direct=5498 zero_component=590"),
        (true, :real, "Heisenberg audit: real samples=512 zero_overlap=385 green2=1721 green4=5817 green6=19585"),
        (true, :cmp, "Heisenberg audit: complex samples=512 zero_overlap=371 green2=1706 green4=5802 green6=19450"),
    )
        mktempdir() do dir
            list, opt_para = lanczos2_audit_input(dir, exchange, mode)
            setting = exchange ? "MVMC_LANCZOS2_HEISENBERG_AUDIT" : "MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT"
            run_case(tag) = run_phys_cal_from_namelist(
                list; mode, opt_para, output_dir=joinpath(dir, tag),
            )
            log = joinpath(dir, "report")
            withenv(setting=>"1", "MVMC_LANCZOS2_STATE_CHECK"=>"1") do
                open(io -> redirect_stdout(() -> run_case("audit"), io), log, "w")
            end
            @test "Lanczos2 $report" in readlines(log)
            @test run_case("normal").status == 0
            for file in ("zvo_ls2_out_001.dat", "zvo_ls2_moment_001.dat")
                @test read(joinpath(dir, "audit", file)) == read(joinpath(dir, "normal", file))
            end
            withenv("MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE"=>"1") do
                @test_throws "local power failure on rank 0, sample 0" run_case("failure")
                @test !isfile(joinpath(dir, "failure", "zvo_ls2_out_001.dat"))
            end
        end
    end
end
