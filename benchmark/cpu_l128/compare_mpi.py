"""Run all three MPI implementations on the same L=128 inputs."""
import argparse
import math
import os
from pathlib import Path
import re
import shutil
from statistics import median
import subprocess
import tempfile
from time import perf_counter

here = Path(__file__).resolve().parent


def compare(args, root):
    env = dict(os.environ, JULIA_MVMC_MPI="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MVMC_RS_INNER_THREADS="1", RAYON_NUM_THREADS="1")
    launch = [args.mpiexec, "-n", str(args.ranks)]
    chains = args.ranks // args.split
    times = {}
    for impl in ("Julia", "C", "Rust"):
        for name in ("opt", "phys"):
            directory = root / impl / name
            shutil.copytree(args.inputs / name, directory)
            params = directory / "modpara.def"
            text = params.read_text()
            settings = {"NVMCSample": 320 // chains, "NSplitSize": args.split,
                        "NSROptItrStep": args.steps}
            if name == "phys":
                settings["NDataQtySmp"] = args.measurements
            for key, value in settings.items():
                text, count = re.subn(rf"(?m)^{key}\s+\d+", f"{key} {value}", text)
                assert count == 1
            params.write_text(text)
            times[impl, name] = []

    julia = launch + ["julia", "--startup-file=no", "-t1", f"--project={here.parents[1]}"]
    if args.sysimage:
        julia.append(f"--sysimage={args.sysimage.resolve()}")
    if args.cli:
        julia += [str(here.parents[1] / "tool" / "vmc.jl"), "-e", "namelist.def"]
    else:
        julia += [str(here / "mpi_worker.jl"), str(root / "Julia"), str(args.ranks), str(args.steps)]
    if not args.cold:
        output = subprocess.check_output(julia + [str(args.reps)], env=env, text=True)
        for line in output.splitlines():
            if line.startswith("MPI_TIMING "):
                print(line, flush=True)
            if line.startswith("TIME "):
                _, name, trial, seconds = line.split()
                print("Julia", name, trial, seconds, flush=True)
                if int(trial):
                    times["Julia", name].append(float(seconds))
    for name in ("opt", "phys"):
        for trial in range(args.reps+1):
            order = [("C", args.c), ("Rust", args.rust)]
            if args.cold:
                order.append(("Julia", None))
            for impl, binary in (order if trial % 2 == 0 else reversed(order)):
                if impl == "Julia":
                    if args.cli:
                        cmd = julia + (["zqp_opt.dat"] if name == "phys" else [])
                    else:
                        cmd = julia + ["0", name]
                else:
                    cmd = launch + [str(binary.resolve()), "namelist.def"]
                    if name == "phys":
                        cmd.append("zqp_opt.dat")
                start = perf_counter()
                subprocess.run(cmd, cwd=root / impl / name, env=env, check=True, stdout=subprocess.DEVNULL)
                elapsed = perf_counter()-start
                print(impl, name, trial, elapsed, flush=True)
                if trial:
                    times[impl, name].append(elapsed)

        def table(impl, kind, index):
            indexed = impl == "C" or name == "phys" or (args.cli and impl == "Julia")
            suffix = f"_{index:03d}" if indexed else ""
            path = root / impl / name / "output" / f"zvo_{kind}{suffix}.dat"
            rows = path.read_text().splitlines()
            if kind == "out":
                assert len(rows) == (args.steps if name == "opt" else 1)
            values = [float(x) for row in rows for x in row.split()]
            assert values and all(map(math.isfinite, values))
            return values

        for impl in ("Julia", "C", "Rust"):
            assert len(times[impl, name]) == args.reps
            print(impl, name, "median", median(times[impl, name]), flush=True)
        for kind in (["out"] if name == "opt" else ["out", "cisajs", "cisajscktalt"]):
            # Compare every measurement from one launch, including the final output file.
            errors = {"Julia": 0.0, "Rust": 0.0}
            count = args.measurements if name == "phys" else 1
            for index in range(1, count + 1):
                ref = table("C", kind, index)
                for impl in errors:
                    values = table(impl, kind, index)
                    assert len(values) == len(ref)
                    delta = max(abs(x-y) for x, y in zip(values, ref))
                    errors[impl] = max(errors[impl], delta)
            for impl, delta in errors.items():
                print(impl, name, kind, "max_abs", delta, flush=True)
                assert delta < 1e-8


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("c", "rust", "inputs"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--split", type=int, default=1)
    parser.add_argument("--steps", type=int, default=5)
    parser.add_argument("--measurements", type=int, default=1,
                        help="NDataQtySmp for PhysCal (320 total samples per measurement)")
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--cold", action="store_true",
                        help="time each Julia job from mpiexec through process exit too")
    parser.add_argument("--cli", action="store_true",
                        help="use tool/vmc.jl for Julia and include process launch for all jobs")
    parser.add_argument("--sysimage", type=Path, help="optional Julia system image")
    args = parser.parse_args()
    args.cold |= args.cli
    assert min(args.split, args.ranks, args.steps, args.reps, args.measurements) >= 1
    assert args.ranks % args.split == 0 and 320 % (args.ranks // args.split) == 0
    with tempfile.TemporaryDirectory() as tmp:
        compare(args, Path(tmp))
