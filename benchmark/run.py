"""Compare standalone solver latency. Run from any directory after building all three suites."""
import argparse
import csv
import hashlib
from itertools import permutations
from pathlib import Path
import platform
import random
import statistics
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
BIN = {"mpfr": ROOT / "mpfr", "malachite": ROOT / "malachite/target/release",
       "dashu": ROOT / "dashu/target/release"}
# Each problem has its own size unit and cost curve.
LARGE = [10000, 30000, 10000, 10000, 10000, 10000, 30000, 10000, 10000,
         1000000, 10000, 10000, 2000, 1000, 1000, 2000, 500, 10000, 5000,
         2000, 5000, 200, 300, 80]
ANSWERS = """5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014""".split()


def invoke(impl, problem, size, timeout):
    cmd = [BIN[impl] / problem, str(size)]
    if impl == "dashu":
        cmd = [BIN[impl] / "many-digits-dashu", problem, str(size)]
    start = time.perf_counter_ns()
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                            check=True, timeout=timeout)
    elapsed = time.perf_counter_ns() - start
    return elapsed, result.stdout


def metadata():
    info = [platform.platform(), platform.machine(), platform.python_version()]
    for cmd in (["cc", "--version"], ["rustc", "--version"], ["brew", "list", "--versions", "gmp", "mpfi", "mpfr"]):
        try:
            output = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL)
            info.append(", ".join(output.splitlines()) if cmd[0] == "brew" else output.splitlines()[0])
        except (OSError, subprocess.SubprocessError):
            pass
    if platform.system() == "Darwin":
        output = subprocess.run(["system_profiler", "SPHardwareDataType"], capture_output=True, text=True)
        info.extend(line.strip() for line in output.stdout.splitlines() if line.strip().startswith(("Chip:", "Memory:")))
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new results directory")
    parser.add_argument("--rounds", "--pairs", type=int, default=6, help="measured rounds per case (multiple of six)")
    parser.add_argument("--timeout", type=float, default=120, help="seconds per invocation")
    args = parser.parse_args()
    if args.rounds < 6 or args.rounds % 6 or args.timeout <= 0:
        parser.error("use a positive timeout and a positive multiple of six rounds")
    host = metadata()
    cases = []
    for i, size in enumerate(LARGE, 1):
        name = f"c{i:02}"
        for impl in BIN:
            _, answer = invoke(impl, name, 10, args.timeout)
            if answer != (ANSWERS[i-1] + "\n").encode():
                raise ValueError(f"{impl} {name} failed Table 1")
        cases.extend([(name, "medium", size // 4), (name, "large", size)])
    random.Random(2005).shuffle(cases)
    args.output.mkdir(parents=True, exist_ok=False)
    summaries = {}
    with (args.output / "samples.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["problem", "tier", "size", "round", "position", "implementation", "elapsed_ns", "stdout_sha256"])
        for problem, tier, size in cases:
            baseline = invoke("mpfr", problem, size, args.timeout)[1]
            digits = baseline[:-1]
            expected_len = 10 if problem in ("c23", "c24") else size
            if (baseline[-1:] != b"\n" or not digits.isdigit()
                    or (problem != "c20" and len(digits) != expected_len)):
                raise ValueError(f"invalid output from {problem} at {size}")
            for impl in ("malachite", "dashu"):
                if invoke(impl, problem, size, args.timeout)[1] != baseline:
                    raise ValueError(f"{impl} disagrees for {problem} at {size}")
            digest = hashlib.sha256(baseline).hexdigest()
            samples = {impl: [] for impl in BIN}
            orders = list(permutations(BIN))
            for pair in range(args.rounds):
                order = orders[pair % len(orders)]
                for pos, impl in enumerate(order, 1):
                    elapsed, answer = invoke(impl, problem, size, args.timeout)
                    if answer != baseline:
                        raise ValueError(f"{impl} {problem} {size} changed output")
                    writer.writerow([problem, tier, size, pair+1, pos, impl, elapsed, digest])
                    samples[impl].append(elapsed / 1e6)
            file.flush()
            summaries[problem, tier] = (size, *(statistics.median(v) for v in samples.values()))
    lines = ["# CLI benchmark results", "", " · ".join(host), "",
             f"Each cell reports the median wall time in milliseconds over {args.rounds} runs per implementation. "
             "Ratios divide each Rust median by the MPFR median. Every timed output matched byte for byte.", ""]
    for tier in ("medium", "large"):
        rows = [(problem, *values) for (problem, t), values in sorted(summaries.items()) if t == tier]
        totals = [sum(row[i] for row in rows)/1000 for i in (2,3,4)]
        ratios = [statistics.geometric_mean(row[i]/row[2] for row in rows) for i in (3,4)]
        lines += [f"## {tier.capitalize()}", "",
                  f"Sum of problem medians in seconds — MPFR {totals[0]:.3f}, Malachite {totals[1]:.3f}, Dashu {totals[2]:.3f}. "
                  f"Geometric mean time relative to MPFR — Malachite {ratios[0]:.2f}×, Dashu {ratios[1]:.2f}×.", "",
                  "| Problem | Size | MPFR ms | Malachite ms | Dashu ms | Malachite/MPFR | Dashu/MPFR |",
                  "|---|---:|---:|---:|---:|---:|---:|"]
        lines += [f"| {p.upper()} | {n:,} | {c:.3f} | {m:.3f} | {d:.3f} | {m/c:.2f}× | {d/c:.2f}× |" for p,n,c,m,d in rows]
        lines.append("")
    (args.output / "results.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
