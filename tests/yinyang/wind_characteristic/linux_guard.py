#!/usr/bin/env python3
"""Linux process-tree RSS and system MemAvailable guard for one isolated task."""
import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import time


def memory_fraction():
    rows = dict(line.split(":", 1) for line in Path("/proc/meminfo").read_text().splitlines())
    return 1 - int(rows["MemAvailable"].split()[0])/int(rows["MemTotal"].split()[0])


def process_table():
    table = {}
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        try:
            fields = (Path("/proc")/entry/"stat").read_text().rsplit(")", 1)[-1].split()
            table[int(entry)] = (int(fields[1]), int(fields[19]), int(fields[21]))
        except (OSError, IndexError, ValueError, UnicodeError):
            continue
    return table


def sample(parent, known):
    table = process_table()
    ids = {pid for pid, birth in known.items() if pid in table and table[pid][1] == birth}
    ids.add(parent)
    while True:
        children = {pid for pid, (ppid, _, _) in table.items() if ppid in ids}
        if children <= ids:
            break
        ids.update(children)
    live = {pid: table[pid][1] for pid in ids if pid in table}
    return live, sum(max(0, table[pid][2]) for pid in live) * os.sysconf("SC_PAGE_SIZE")


def terminate(proc, live):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            pass
        for pid in sample(proc.pid, live)[0]:
            try:
                os.kill(pid, sig)
            except ProcessLookupError:
                pass
        if sig == signal.SIGTERM:
            time.sleep(.15)
    proc.wait(timeout=10)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--limit-mib", type=int, required=True)
    p.add_argument("--interval", type=float, default=.15)
    p.add_argument("--timeout-seconds", type=float, default=3600)
    p.add_argument("command", nargs=argparse.REMAINDER)
    a = p.parse_args()
    command = a.command[1:] if a.command[:1] == ["--"] else a.command
    if not command or a.limit_mib < 1 or not 0 < a.interval <= 1:
        p.error("command, positive budget and interval <=1s required")
    a.out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    initial = maximum = memory_fraction()
    rss_peak = 0
    proc, reason, live = None, None, {}
    code = 125
    samples = 0
    with (a.out/"command.log").open("w") as out, (a.out/"command.err").open("w") as err:
        try:
            if initial >= .65:
                reason = "system_start_limit"
            else:
                proc = subprocess.Popen(command, stdout=out, stderr=err, start_new_session=True)
                while True:
                    live, rss = sample(proc.pid, live)
                    fraction = memory_fraction()
                    maximum = max(fraction, maximum)
                    rss_peak = max(rss, rss_peak)
                    samples += 1
                    elapsed = time.monotonic() - start
                    if fraction >= .70:
                        reason = "system_memory_limit"
                    elif rss > a.limit_mib * 2**20:
                        reason = "memory_limit"
                    elif elapsed >= a.timeout_seconds:
                        reason = "time_limit"
                    elif proc.poll() is not None:
                        live, _ = sample(proc.pid, live)
                        if set(live) - {proc.pid}:
                            reason = "surviving_descendants"
                        else:
                            code = proc.returncode
                            break
                    if reason:
                        terminate(proc, live)
                        break
                    time.sleep(a.interval)
        except BaseException as exc:
            reason = f"monitor_error: {exc}"
            if proc is not None:
                terminate(proc, live)
    report = dict(command=command, initial_system_percent=initial*100,
                  peak_system_percent=maximum*100, limit_mib=a.limit_mib,
                  peak_rss_mib=rss_peak/2**20, samples=samples,
                  wall=time.monotonic()-start, returncode=code, stop_reason=reason)
    (a.out/"summary.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report))
    raise SystemExit(code)


if __name__ == "__main__":
    main()
