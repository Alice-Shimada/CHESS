"""Table 8. Requires Python 3.9+, psutil and wolframscript.
Run python3 experiments/measure_rss.py CHESS 3 or replace CHESS 3 by DiffExp 0.
Reads pbb_matched.wls inputs. Writes out/METHOD-rss.json only for a complete,
successful set of first/warm calls. RSS is descriptive, with no fixed target.
"""
import argparse
import json
import os
from pathlib import Path
import queue
import signal
import subprocess
import threading
import time

import psutil

HERE = Path(__file__).resolve().parent
PERIOD = 0.05


def tree_rss(root):
    """Sum resident bytes. Shared pages may contribute once per process."""
    total = 0
    try:
        children = root.children(recursive=True)
    except psutil.NoSuchProcess:
        return 0
    for proc in [root, *children]:
        try:
            total += proc.memory_info().rss
        except psutil.NoSuchProcess:
            pass
    return total


def sample(proc, timeout):
    # A blocking read on stdout would miss almost all the transport. Keep
    # sampling while Wolfram is silent and scope each peak to its own phase.
    lines = queue.Queue()

    def read_output():
        for line in proc.stdout:
            lines.put(line.rstrip())
        lines.put(None)

    threading.Thread(target=read_output, daemon=True).start()
    root = psutil.Process(proc.pid)
    deadline = time.monotonic() + timeout
    phase = None
    peaks = {}
    while True:
        if time.monotonic() > deadline:
            raise SystemExit("Timed out. Incomplete run excluded.")
        if phase is not None:
            peaks[phase] = max(peaks[phase], tree_rss(root) / 2**20)
        try:
            line = lines.get(timeout=PERIOD)
        except queue.Empty:
            continue
        if line is None:
            break
        print(line, flush=True)
        if line.startswith("PHASE_START|"):
            name = line.split("|")[1]
            if phase is not None or name in peaks:
                raise SystemExit("Duplicate or overlapping phase")
            phase = name
            peaks[phase] = 0
        elif line.startswith("PHASE_END|"):
            if phase != line.split("|")[1]:
                raise SystemExit("Unpaired phase marker")
            phase = None
    if phase is not None:
        raise SystemExit("Unfinished phase")
    return peaks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["CHESS", "DiffExp"])
    parser.add_argument("repeats", type=int)
    args = parser.parse_args()
    if args.repeats < 0:
        parser.error("repeats must be nonnegative")
    cmd = ["wolframscript", "-file", str(HERE / "pbb_matched.wls"),
           args.method, str(args.repeats)]
    dest = HERE / "out" / (args.method + "-rss.json")
    dest.unlink(missing_ok=True)
    # Only this invocation belongs to the new process group. A failed
    # measurement must never terminate another Wolfram session.
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, start_new_session=True)
    try:
        peaks = sample(proc, 285)
        code = proc.wait(timeout=10)
        if code:
            return code
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
    expected = ["first"] + [f"warm{i+1}" for i in range(args.repeats)]
    if list(peaks) != expected or min(peaks.values()) <= 0:
        raise SystemExit("Missing phase or no RSS samples")
    summary = {"nominal_seconds": PERIOD, "peak_summed_rss_MiB": peaks}
    dest.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
