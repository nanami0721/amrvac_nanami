#!/usr/bin/env python3
"""Run a generated directory of independent spherical wind cases."""
import argparse
from fnmatch import fnmatch
from hashlib import sha256
import json
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("cases", type=Path)
    parser.add_argument("--arch", default="debug")
    parser.add_argument("--ranks", type=int)
    parser.add_argument("--match", default="*")
    parser.add_argument("--gzip", action="store_true")
    parser.add_argument("--restart", type=Path)
    parser.add_argument("--off",type=Path)
    parser.add_argument("--max-seconds",type=int,default=3600)
    parser.add_argument("--partition",type=int,default=0)
    parser.add_argument("--partitions",type=int,default=1)
    parser.add_argument("--cores")
    parser.add_argument("--budget-mib",type=int)
    parser.add_argument("--interleave-timing",action="store_true")
    args = parser.parse_args()
    work, cases = args.work.resolve(), args.cases.resolve()
    binary = work/args.arch/"amrvac"
    if not binary.exists():
        parser.error(f"missing executable {binary}")
    is_mac = sys.platform == "darwin"
    ranks = args.ranks or (2 if is_mac else 8)
    if is_mac and not 2 <= ranks <= 4 or not is_mac and not 8 <= ranks <= 64:
        parser.error("MPI rank count exceeds the selected machine budget")
    if not 0<=args.partition<args.partitions or (is_mac and args.partitions>1):
        parser.error("invalid run partition or multiple Mac MPI groups")
    if args.cores and (is_mac or len(args.cores.split(","))!=ranks):
        parser.error("provide one AMAX physical core per rank")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    if is_mac:
        env["PATH"] = "/usr/local/openmpi/bin:/opt/homebrew/bin:" + env["PATH"]
        guard = work/"source/tests/yinyang/interface_transport/convergence/memory_guard.py"
        mpi = ["mpirun", "--bind-to", "none", "-np", str(ranks)]
    else:
        env["PATH"] = "/opt/openmpi-5.0.8/bin:" + env["PATH"]
        env["LD_LIBRARY_PATH"] = "/opt/openmpi-5.0.8/lib:" + env.get("LD_LIBRARY_PATH", "")
        guard = HERE/"linux_guard.py"
        placement = f"pe-list={args.cores}:ordered" if args.cores else "core"
        mpi = ["mpirun", "--bind-to", "core", "--map-by", placement, "-np", str(ranks)]
    selected = [path for path in sorted(cases.iterdir())
                if fnmatch(path.name,args.match) and (path/"amrvac.par").is_file()]
    if args.interleave_timing:
        # Timing namelists are named in their already interleaved execution order.
        selected.sort(key=lambda p:p.name)
    selected = selected[args.partition::args.partitions]
    if not selected:
        parser.error("no matching configured cases")
    exe_sha = sha256(binary.read_bytes()).hexdigest()
    restart_file = args.restart.resolve() if args.restart else None
    restart_sha = None
    if restart_file:
        filenames = [Path(str(restart_file).replace("{patch}", p)) for p in ["yin","yang"]] \
            if "{patch}" in str(restart_file) else [restart_file]
        restart_sha = [sha256(f.read_bytes()).hexdigest() for f in filenames]
    if args.off and not args.off.resolve().is_dir():
        parser.error("missing OFF lookup directory")
    for case in selected:
        marker = case/"PASSED"
        if args.off:
            off_link=case/"off"
            if not off_link.exists():
                off_link.symlink_to(args.off.resolve(),target_is_directory=True)
            if off_link.resolve()!=args.off.resolve():
                raise SystemExit(f"{case}: conflicting OFF table location")
        fingerprint = dict(executable=exe_sha, input=sha256((case/"amrvac.par").read_bytes()).hexdigest(),
                           ranks=ranks, cores=args.cores, restart=restart_sha)
        if marker.exists():
            previous = marker.read_text().splitlines()
            if len(previous)==2 and json.loads(previous[1])==fingerprint:
                continue
            raise SystemExit(f"{case}: completed result has different or missing provenance; use a new output path")

        guard_out = case/"guard"
        if guard_out.exists():
            retry = 1
            while (case/f"guard-retry{retry}").exists():
                retry += 1
            guard_out = case/f"guard-retry{retry}"
        record_limit = args.budget_mib or (6144 if is_mac else 32768)
        if not 0 < record_limit <= (6144 if is_mac else 32768):
            parser.error("requested guard budget exceeds the platform's first-run budget")
        command = [sys.executable,str(guard),"--out",str(guard_out),"--limit-mib",
                   str(record_limit),"--timeout-seconds",str(args.max_seconds),"--",*mpi,str(binary),"-i","amrvac.par"]
        if restart_file:
            command.extend(["-if", str(restart_file)])
        print(case.name, flush=True)
        with (case/"launcher.log").open("a") as log:
            result = subprocess.run(command,cwd=case,env=env,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode != 0 or "Finished AMRVAC" not in (guard_out/"command.log").read_text():
            raise SystemExit(f"{case}: see {guard_out/'command.err'} and {guard_out/'command.log'}")
        if args.gzip:
            for pattern in ["faces-p*.bin","probes-p*.bin","timing-p*.dat"]:
                for original in case.glob(pattern):
                    with original.open("rb") as src, gzip.open(str(original)+".gz","wb",compresslevel=3) as dst:
                        shutil.copyfileobj(src,dst)
                    original.unlink()
        marker.write_text(guard_out.name+"\n"+json.dumps(fingerprint,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
