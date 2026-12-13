module ExpertCLI

# Expert-mode CLI for serial jobs and independent MPI groups.
using MPI
using ..MVMCOptimizers: run_para_opt_from_namelist, run_phys_cal_from_namelist
using MVMCExpertModeParsers: parse_namelist_content, parse_modpara_def
using Printf

const USAGE = """
Usage: vmc.jl [-b] [-o] [-F interval] [-e | -m N dirs | -s] input [initial.def]
  -e   read an Expert namelist (default)
  -s   generate the namelist with vmcdry.out, then run the Julia solver
  -m   divide MPI ranks among N directories
  -o   use OptTrans weights specified by the namelist
  -b   write binary parameter records
  -F   maximum steps between flushes (Julia closes the files every step)
  -v, --version   print compatibility version and source revision
Short options can be grouped, e.g. -beF2 or -om2 dirs input."""

function options(args)
    count = nothing
    binary = false
    opt_trans = false
    standard = false
    # C scans for --version up to -- before handing short options to getopt.
    for arg in args
        arg == "--" && break
        arg == "--version" && return :version
    end
    files = String[]
    i = 1
    while i <= length(args)
        arg = args[i]
        i += 1
        if arg == "--"
            append!(files, args[i:end])
            break
        elseif arg == "--help"
            return :help
        elseif arg == "-" || !startswith(arg, "-")
            push!(files, arg)
            continue
        end

        # getopt consumes the remainder of a group as the argument to -F or
        # -m. Only when the option is last does it consume the next token.
        flags = SubString(arg, 2)
        for j in eachindex(flags)
            flag = flags[j]
            if flag in ('m', 'F')
                if j == lastindex(flags)
                    i <= length(args) || error("Expected an argument for -$flag")
                    value = args[i]
                    i += 1
                else
                    value = SubString(flags, nextind(flags, j))
                end
                number = tryparse(Cint, value; base=10)
                isnothing(number) && error("Expected an integer for -$flag")
                if flag == 'm'
                    standard = false
                    count = Int(number)
                else
                    number >= 1 || error("Expected -F with a positive interval")
                end
                break
            elseif flag in ('e', 's')
                standard = flag == 's'
                count = nothing
            elseif flag == 'o'
                opt_trans = true
            elseif flag == 'b'
                binary = true
            elseif flag == 'h'
                return :help
            elseif flag == 'v'
                return :version
            else
                error("Unknown option -$flag")
            end
        end
    end
    first_input = isnothing(count) ? 1 : 2
    first_input <= length(files) <= first_input+1 || error(USAGE)
    list = files[first_input]
    if standard
        if MPI.Comm_rank(MPI.COMM_WORLD) == 0
            generator = get(ENV, "MVMC_150_DRY_BIN", "vmcdry.out")
            run(`$generator $list`)
        end
        MPI.Barrier(MPI.COMM_WORLD)
        list = "namelist.def"
    end
    return (; count, binary, opt_trans, dirs=isnothing(count) ? nothing : files[1],
            list, initial=get(files, first_input+1, nothing))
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
    args = (; mode, output_dir, binary_output=opt.binary, opt_trans=opt.opt_trans, _group=group)
    root = MPI.Comm_rank(isnothing(group) ? MPI.COMM_WORLD : group) == 0
    if root && mode != :fsz && any(x -> first(x) == "BF", files)
        println("BackFlow non-FSZ path: Julia canonical sampling")
    end
    if p.vmc_calc_mode == 1
        job = run_phys_cal_from_namelist(opt.list; opt_para=opt.initial, args...)
    elseif p.vmc_calc_mode == 0
        job = run_para_opt_from_namelist(opt.list; nsteps=p.nsr_opt_itr_step,
                                         initial_def=opt.initial, args...)
        if root
            for table in (opt.binary ? ("out",) : ("out", "var"))
                prefix = joinpath(output_dir, p.c_data_file_head * "_" * table)
                suffix = @sprintf("_%03d.dat", p.n_data_idx_start)
                # A failed SR solve can still have pre-update measurements.
                !iszero(job.status) && !isfile(prefix * ".dat") && continue
                mv(prefix * ".dat", prefix * suffix; force=true)
            end
        end
    else
        error("Expected NVMCCalMode 0 or 1")
    end
    return job.status
end

function print_info(action)
    if action === :help
        println(USAGE)
    else
        root = dirname(dirname(@__DIR__))
        revision = try
            strip(read(pipeline(`git -C $root rev-parse --short=8 HEAD`; stderr=devnull), String))
        catch
            "unknown"
        end
        println("Julia-mVMC version 1.5.0 ($revision)")
    end
end

function main(args)
    MPI.Init()
    world_rank = MPI.Comm_rank(MPI.COMM_WORLD)
    failed = try
        opt = options(args)
        if opt isa Symbol
            world_rank == 0 && print_info(opt)
            MPI.Finalize()
            return nothing
        end
        group = isnothing(opt.count) ? nothing : split_jobs(opt.count, opt.dirs)
        status = run_job(opt, group)
        # A solver status is collective within the group. Let the other
        # MultiDef groups finish and write their own checkpoints (#216).
        MPI.Allreduce(Int(!iszero(status)), max, MPI.COMM_WORLD)
    catch err
        println(stderr, "Rank ", MPI.Comm_rank(MPI.COMM_WORLD), " in ", pwd(), ": ",
                sprint(showerror, err))
        flush(stderr)
        # A sibling group may already be waiting at the pre-measurement barrier.
        MPI.Abort(MPI.COMM_WORLD, 1)
    end
    MPI.Finalize()
    # As in vmcmain.c, a single nonzero exit avoids Open MPI launcher hangs.
    world_rank == 0 && !iszero(failed) && exit(1)
    return nothing
end

# The command accepts Julia strings and optional file names. Cache both
# concrete restart cases as inference splits on the optional arguments.
if ccall(:jl_generating_output, Cint, ()) != 0
    precompile(main, (Vector{String},))
    for initial in (String, Nothing)
        args = NamedTuple{(:count,:binary,:opt_trans,:dirs,:list,:initial),Tuple{Nothing,Bool,Bool,Nothing,String,initial}}
        precompile(run_job, (args, Nothing))
    end
end

end # module
