using MPI, MVMCOptimizers, LinearAlgebra
MPI.Init()
BLAS.set_num_threads(1)
function benchmark_mpi(root, ranks, steps, reps, names)
    comm = MPI.COMM_WORLD
    @assert MPI.Comm_size(comm) == ranks
    for name in names
        input = joinpath(root, name)
        list = joinpath(input, "namelist.def")
        output_dir = joinpath(input, "output")
        for trial in 0:reps
            MPI.Barrier(comm)
            start = MPI.Wtime()
            result = name == "opt" ?
                run_para_opt_from_namelist(list; nsteps=steps, mode=:real, output_dir) :
                run_phys_cal_from_namelist(list; opt_para=joinpath(input, "zqp_opt.dat"),
                                           mode=:real, output_dir)
            @assert result.status == 0
            MPI.Barrier(comm)
            elapsed = MPI.Allreduce(MPI.Wtime()-start, max, comm)
            if MPI.Comm_rank(comm) == 0
                println("TIME $name $trial $elapsed")
                flush(stdout)
            end
        end
    end
end
names = length(ARGS) == 5 ? (ARGS[5],) : ("opt", "phys")
benchmark_mpi(ARGS[1], parse.(Int, ARGS[2:4])..., names)
MPI.Finalize()
