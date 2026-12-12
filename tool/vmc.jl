# Expert-mode CLI for serial jobs and independent MPI groups.
using MPI
using MVMCOptimizers
using MVMCExpertModeParsers: parse_namelist_content, parse_modpara_def
using Printf

function options(args)
    count = nothing
    binary = false
    i = 1
    while i <= length(args) && startswith(args[i], "-")
        option = args[i]
        if option == "-m"
            i += 1
            i <= length(args) || error("Expected -m N")
            count = tryparse(Int, args[i]; base=10)
            isnothing(count) && error("Expected an integer group count for -m")
        elseif option == "-e"
            count = nothing
        elseif option == "-b"
            binary = true
        elseif option == "--"
            i += 1
            break
        else
            error("Unknown option $option")
        end
        i += 1
    end
    first_input = i + !isnothing(count)
    first_input <= length(args) <= first_input+1 ||
        error("Usage: vmc.jl [-b] [-e | -m N dirs] namelist.def [initial.def]")
    return (; count, binary, dirs=isnothing(count) ? nothing : args[i],
            list=args[first_input], initial=get(args,first_input+1,nothing))
end

function split_jobs(count, path)
    comm = MPI.COMM_WORLD
    rank, size = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    1 <= count <= size || error("N must be between 1 and MPI size ($size)")
    # Resolve the complete list on rank zero before any rank changes directory.
    names = if rank == 0
        isfile(path) || error("DirListFile is incomplete or unreadable: $path")
        fields = split(read(path, String))
        length(fields) >= count || error("DirListFile is incomplete or unreadable")
        [String(name) for name in fields[1:count]]
    else
        nothing
    end
    names = MPI.bcast(names, 0, comm)
    base, extra = divrem(size, count)
    if extra != 0 && rank == 0
        @warn "load imbalance" size count
    end
    boundary = (base+1)*extra
    group = rank < boundary ? rank ÷ (base+1) : extra + (rank-boundary) ÷ base
    dir = names[group+1]
    ncodeunits(dir) <= 255 || error("directory name is too long (maximum 255 bytes)")
    isdir(dir) || error("chdir() failed for $dir")
    cd(dir)
    MPI.Barrier(comm)
    return MPI.Comm_split(comm, group, rank)
end

function run_job(opt, group)
    files = parse_namelist_content(read(opt.list, String))
    para = only(file for (key,file) in files if lowercase(key) == "modpara")
    result = parse_modpara_def(joinpath(dirname(opt.list), para))
    result.success || error(result.error_message)
    p = result.data
    output_dir = isempty(p.output_dir) ? "output" : p.output_dir
    mode = any(x -> first(x) in ("OrbitalGeneral", "OrbitalParallel"), files) ? :fsz : :real
    # Solver dispatch uses the flags read from the orbital and RBM definitions.
    args = (; mode, output_dir, binary_output=opt.binary, _group=group)
    root = MPI.Comm_rank(isnothing(group) ? MPI.COMM_WORLD : group) == 0
    if root && mode != :fsz && any(x -> first(x) == "BF", files)
        println("BackFlow non-FSZ path: Julia canonical sampling")
    end
    if p.vmc_calc_mode == 1
        job = run_phys_cal_from_namelist(opt.list; opt_para=opt.initial, args...)
    elseif p.vmc_calc_mode == 0
        job = run_para_opt_from_namelist(opt.list; nsteps=p.nsr_opt_itr_step,
                                         initial_def=opt.initial, args...)
        if root && iszero(job.status)
            for table in (opt.binary ? ("out",) : ("out", "var"))
                prefix = joinpath(output_dir, p.c_data_file_head * "_" * table)
                suffix = @sprintf("_%03d.dat", p.n_data_idx_start)
                mv(prefix * ".dat", prefix * suffix; force=true)
            end
        end
    else
        error("Expected NVMCCalMode 0 or 1")
    end
    iszero(job.status) || error("Solver failed with status $(job.status)")
end

function main(args)
    if args == ["-v"] || args == ["--version"]
        root = dirname(@__DIR__)
        revision = try
            strip(read(pipeline(`git -C $root rev-parse --short=8 HEAD`; stderr=devnull), String))
        catch
            "unknown"
        end
        println("Julia-mVMC version 1.5.0 ($revision)")
        return
    end
    MPI.Init()
    try
        opt = options(args)
        group = isnothing(opt.count) ? nothing : split_jobs(opt.count, opt.dirs)
        run_job(opt, group)
        MPI.Barrier(MPI.COMM_WORLD)
    catch err
        println(stderr, "Rank ", MPI.Comm_rank(MPI.COMM_WORLD), " in ", pwd(), ": ",
                sprint(showerror, err))
        flush(stderr)
        # A sibling group may already be waiting at the pre-measurement barrier.
        MPI.Abort(MPI.COMM_WORLD, 1)
    end
    MPI.Finalize()
end

main(ARGS)
