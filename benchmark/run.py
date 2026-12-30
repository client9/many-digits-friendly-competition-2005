"""Compare standalone solver latency. Run from any directory after building every suite."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
BIN = {"mpfr": ROOT / "mpfr", "malachite": ROOT / "malachite/target/release",
       "dashu": ROOT / "dashu/target/release",
       "arb": ROOT / "native/arb/solver", "cln": ROOT / "native/cln/solver",
       "libbf": ROOT / "native/libbf/solver",
       "mpmath-gmpy2": ROOT / "python/.venv/bin/python", "mpmath-python": ROOT / "python/.venv/bin/python"}
NAMES = {"mpfr": "MPFR", "malachite": "Malachite", "dashu": "Dashu", "arb": "Arb", "cln": "CLN", "libbf": "libbf",
         "mpmath-gmpy2": "mpmath (gmpy2)", "mpmath-python": "mpmath (pure Python)"}
# This variable makes mpmath ignore gmpy2 and use Python integers.
ENV = {"mpmath-python": {**os.environ, "MPMATH_NOGMPY": "1"}}
# Each problem has its own size unit and cost curve.
LARGE = [10000, 30000, 10000, 10000, 10000, 10000, 30000, 10000, 10000,
         1000000, 10000, 10000, 2000, 1000, 1000, 2000, 500, 10000, 5000,
         2000, 5000, 200, 300, 80]
# Extra-large sizes keep process startup small for the fastest libraries.
XLARGE = [100000, 300000, 100000, 100000, 100000, 100000, 300000, 100000, 100000,
          10000000, 100000, 100000, 8000, 10000, 4000, 8000, 2000, 100000, 50000,
          8000, 50000, 400, 1200, 240]
# Every solver prints a proven constant string for this problem, with no arithmetic.
SHORTCUTS = ("c10",)
ANSWERS = """5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014""".split()


def invoke(impl, problem, size, timeout):
    cmd = [BIN[impl] / problem, str(size)]
    if impl == "dashu":
        cmd = [BIN[impl] / "many-digits-dashu", problem, str(size)]
    elif impl in ("arb", "cln", "libbf"):
        cmd = [BIN[impl], problem, str(size)]
    elif impl.startswith("mpmath"):
        cmd = [BIN[impl], ROOT / "python/solver.py", problem, str(size)]
    start = time.perf_counter_ns()
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                            check=True, timeout=timeout, env=ENV.get(impl))
    elapsed = time.perf_counter_ns() - start
    return elapsed, result.stdout


def metadata():
    info = [platform.platform(), platform.machine(), platform.python_version()]
    for cmd in ([BIN["mpmath-gmpy2"], "-c", "import gmpy2, mpmath; print('mpmath', mpmath.__version__ + ', gmpy2', gmpy2.version())"],
                ["cc", "--version"], ["rustc", "--version"], ["brew", "list", "--versions", "gmp", "mpfi", "mpfr", "flint", "cln"]):
        try:
            output = subprocess.check_output(cmd, text=True, stderr=subprocess.DEVNULL)
            info.append(", ".join(output.splitlines()) if cmd[0] == "brew" else output.splitlines()[0])
        except (OSError, subprocess.SubprocessError):
            pass
    if platform.system() == "Darwin":
        output = subprocess.run(["system_profiler", "SPHardwareDataType"], capture_output=True, text=True)
        info.extend(line.strip() for line in output.stdout.splitlines() if line.strip().startswith(("Chip:", "Memory:")))
    return info


def balanced_orders(items):
    """Williams design: each item takes each position, and follows each other item, equally often."""
    n = len(items)
    first = [0] + [(i + 1) // 2 if i % 2 else n - i // 2 for i in range(1, n)]
    orders = [[items[(k + shift) % n] for k in first] for shift in range(n)]
    return orders if n % 2 == 0 else orders + [order[::-1] for order in orders]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new results directory")
    parser.add_argument("--rounds", type=int, help="measured rounds per case (default: the fewest balanced rounds of at least six)")
    parser.add_argument("--timeout", type=float, default=120, help="seconds per invocation")
    parser.add_argument("--impls", nargs="+", choices=BIN, default=list(BIN), help="implementations; mpfr is always the baseline")
    parser.add_argument("--tiers", nargs="+", choices=("medium", "large", "xlarge"), default=["medium", "large"])
    args = parser.parse_args()
    impls = [impl for impl in BIN if impl == "mpfr" or impl in args.impls]
    orders = balanced_orders(impls)
    if args.rounds is None:
        args.rounds = len(orders) * -(-6 // len(orders))
    if args.rounds < 1 or args.rounds % len(orders) or args.timeout <= 0:
        parser.error(f"use a positive timeout and a positive multiple of {len(orders)} rounds")
    host = metadata()
    cases = []
    for i, size in enumerate(LARGE, 1):
        name = f"c{i:02}"
        for impl in impls:
            _, answer = invoke(impl, name, 10, args.timeout)
            if answer != (ANSWERS[i-1] + "\n").encode():
                raise ValueError(f"{impl} {name} failed Table 1")
        sizes = {"medium": size // 4, "large": size, "xlarge": XLARGE[i-1]}
        cases.extend((name, tier, sizes[tier]) for tier in ("medium", "large", "xlarge") if tier in args.tiers)
    random.Random(2005).shuffle(cases)
    args.output.mkdir(parents=True, exist_ok=False)
    summaries = {}
    with (args.output / "samples.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["problem", "tier", "size", "round", "position", "implementation", "elapsed_ns", "stdout_sha256"])
        # C10 at size 10 prints ten zeros, so its time is process launch and library loading.
        startup = {impl: [] for impl in impls}
        for pair in range(-1, 3 * len(orders)):
            order = orders[pair % len(orders)]
            for pos, impl in enumerate(order, 1):
                elapsed, answer = invoke(impl, "c10", 10, args.timeout)
                if pair >= 0:
                    writer.writerow(["c10", "startup", 10, pair+1, pos, impl, elapsed, hashlib.sha256(answer).hexdigest()])
                    startup[impl].append(elapsed / 1e6)
        for problem, tier, size in cases:
            baseline = invoke("mpfr", problem, size, args.timeout)[1]
            digits = baseline[:-1]
            expected_len = 10 if problem in ("c23", "c24") else size
            if (baseline[-1:] != b"\n" or not digits.isdigit()
                    or (problem != "c20" and len(digits) != expected_len)):
                raise ValueError(f"invalid output from {problem} at {size}")
            for impl in impls[1:]:
                if invoke(impl, problem, size, args.timeout)[1] != baseline:
                    raise ValueError(f"{impl} disagrees for {problem} at {size}")
            digest = hashlib.sha256(baseline).hexdigest()
            samples = {impl: [] for impl in impls}
            for pair in range(args.rounds):
                order = orders[pair % len(orders)]
                for pos, impl in enumerate(order, 1):
                    elapsed, answer = invoke(impl, problem, size, args.timeout)
                    if answer != baseline:
                        raise ValueError(f"{impl} {problem} {size} changed output")
                    writer.writerow([problem, tier, size, pair+1, pos, impl, elapsed, digest])
                    samples[impl].append(elapsed / 1e6)
            file.flush()
            summaries[problem, tier] = (size, [statistics.median(samples[impl]) for impl in impls])
            print(f"{len(summaries)}/{len(cases)} {problem} {tier}", flush=True)
    lines = ["# CLI benchmark results", "", " · ".join(host), "",
             f"Each cell reports the median wall time in milliseconds over {args.rounds} runs per implementation, "
             "with the ratio to the MPFR median in parentheses. Startup is the median time to print ten zeros, "
             "and every cell includes it. Every timed output matched byte for byte.", ""]
    for tier in args.tiers:
        rows = [(problem, *values) for (problem, t), values in sorted(summaries.items()) if t == tier]
        lines += [f"## {tier.capitalize()}", "",
                  "| Implementation | Startup, ms | Sum of medians, s | Geometric mean vs MPFR | Without C10 |", "|---|---:|---:|---:|---:|"]
        for i, impl in enumerate(impls):
            ratios = {p: v[i] / v[0] for p, _, v in rows}
            kept = [r for p, r in ratios.items() if p not in SHORTCUTS]
            lines.append(f"| {NAMES[impl]} | {statistics.median(startup[impl]):.1f} | {sum(v[i] for _, _, v in rows)/1000:.3f} | "
                         f"{statistics.geometric_mean(ratios.values()):.2f}× | {statistics.geometric_mean(kept):.2f}× |")
        lines += ["", "| Problem | Size | " + " | ".join(NAMES[impl] for impl in impls) + " |",
                  "|---|---:|" + "---:|" * len(impls)]
        lines += [f"| {p.upper()} | {n:,} | {v[0]:.3f} | " + " | ".join(f"{x:.3f} ({x/v[0]:.2f}×)" for x in v[1:]) + " |"
                  for p, n, v in rows]
        lines.append("")
    (args.output / "results.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
