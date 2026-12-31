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
BIN = {"mpfr": ROOT / "native/mpfr/solver", "mpfr-tuned": ROOT / "mpfr", "malachite": ROOT / "malachite/target/release",
       "dashu": ROOT / "dashu/target/release",
       "arb": ROOT / "native/arb/solver", "cln": ROOT / "native/cln/solver",
       "libbf": ROOT / "native/libbf/solver",
       "mpmath-gmpy2": ROOT / "python/.venv/bin/python", "mpmath-python": ROOT / "python/.venv/bin/python"}
NAMES = {"mpfr": "MPFR", "mpfr-tuned": "MPFR (tuned)", "malachite": "Malachite", "dashu": "Dashu", "arb": "Arb", "cln": "CLN", "libbf": "libbf",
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
# In a running program, some libraries reread most or all of these answers from a cache.
CACHED = ("c17", "c18")
MAX_ITERATIONS = 10_000_000
ANSWERS = """5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014""".split()


def invoke(impl, problem, size, timeout, iterations=1):
    cmd = [BIN[impl] / problem, str(size)]
    if impl == "dashu":
        cmd = [BIN[impl] / "many-digits-dashu", problem, str(size)]
    elif impl in ("mpfr", "arb", "cln", "libbf"):
        cmd = [BIN[impl], problem, str(size)]
    elif impl.startswith("mpmath"):
        cmd = [BIN[impl], ROOT / "python/solver.py", problem, str(size)]
    if iterations > 1:
        cmd += ["--iterations", str(iterations)]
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


def choose_iterations(impl, problem, size, timeout, target_ns, baseline):
    """Find a count whose extra iterations take about target_ns. One extra is the minimum."""
    def timed(count):
        elapsed, answer = invoke(impl, problem, size, timeout, count)
        if answer != baseline:
            raise ValueError(f"{impl} {problem} {size} changed output after {count} iterations")
        return elapsed

    single, count = timed(1), 2
    while (extra := timed(count) - single) < 0.8 * target_ns and count < MAX_ITERATIONS:
        # Launch noise swamps small counts, so limit each step to tenfold growth.
        wanted = 1.1 * target_ns * (count - 1) / extra if extra > 0 else float("inf")
        count = min(MAX_ITERATIONS, 1 + int(min(max(wanted, count), 10 * (count - 1))))
    return count


def milliseconds(x):
    return f"{x:.3f}" if x >= 1 else f"{x:.4f}"


def loop_report(rows, impls):
    """Summarize (problem, size, milliseconds per further answer) rows for one tier."""
    lines = ["### Each further answer in a running program", "",
             "| Implementation | Sum, s | Geometric mean vs MPFR | Without C17, C18 |", "|---|---:|---:|---:|"]
    for i, impl in enumerate(impls):
        ratios = {p: v[i] / v[0] for p, _, v in rows}
        kept = [r for p, r in ratios.items() if p not in CACHED] or [float("nan")]
        lines.append(f"| {NAMES[impl]} | {sum(v[i] for _, _, v in rows)/1000:.3f} | "
                     f"{statistics.geometric_mean(ratios.values()):.2f}× | {statistics.geometric_mean(kept):.2f}× |")
    lines += ["", "| Problem | Size | " + " | ".join(NAMES[impl] for impl in impls) + " |",
              "|---|---:|" + "---:|" * len(impls)]
    lines += [f"| {p.upper()} | {n:,} | {milliseconds(v[0])} | "
              + " | ".join(f"{milliseconds(x)} ({x/v[0]:.2f}×)" for x in v[1:]) + " |" for p, n, v in rows]
    return lines + [""]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new results directory")
    parser.add_argument("--rounds", type=int, help="measured rounds per case (default: the fewest balanced rounds of at least six)")
    parser.add_argument("--timeout", type=float, default=120, help="seconds per invocation")
    parser.add_argument("--impls", nargs="+", choices=BIN, default=list(BIN), help="implementations; mpfr, from the shared native source, is always the baseline")
    parser.add_argument("--tiers", nargs="+", choices=("medium", "large", "xlarge"), default=["medium", "large"])
    parser.add_argument("--problems", nargs="+", choices=[f"c{i:02}" for i in range(1, 25)], help="run only these problems")
    parser.add_argument("--loop-ms", type=float, default=100,
                        help="work per sample when timing repeated answers in one process; 0 skips this")
    args = parser.parse_args()
    impls = [impl for impl in BIN if impl == "mpfr" or impl in args.impls]
    orders = balanced_orders(impls)
    if args.rounds is None:
        args.rounds = len(orders) * -(-6 // len(orders))
    if args.rounds < 1 or args.rounds % len(orders) or args.timeout <= 0 or args.loop_ms < 0:
        parser.error(f"use a positive timeout, a nonnegative loop time, and a positive multiple of {len(orders)} rounds")
    host = metadata()
    cases = []
    for i, size in enumerate(LARGE, 1):
        name = f"c{i:02}"
        if args.problems and name not in args.problems:
            continue
        for impl in impls:
            _, answer = invoke(impl, name, 10, args.timeout)
            if answer != (ANSWERS[i-1] + "\n").encode():
                raise ValueError(f"{impl} {name} failed Table 1")
        sizes = {"medium": size // 4, "large": size, "xlarge": XLARGE[i-1]}
        cases.extend((name, tier, sizes[tier]) for tier in ("medium", "large", "xlarge") if tier in args.tiers)
    random.Random(2005).shuffle(cases)
    args.output.mkdir(parents=True, exist_ok=False)
    summaries, loops = {}, {}
    with (args.output / "samples.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["problem", "tier", "size", "round", "position", "implementation", "elapsed_ns", "stdout_sha256", "iterations"])
        # C10 at size 10 prints ten zeros, so its time is process launch and library loading.
        startup = {impl: [] for impl in impls}
        for pair in range(-1, 3 * len(orders)):
            order = orders[pair % len(orders)]
            for pos, impl in enumerate(order, 1):
                elapsed, answer = invoke(impl, "c10", 10, args.timeout)
                if pair >= 0:
                    writer.writerow(["c10", "startup", 10, pair+1, pos, impl, elapsed, hashlib.sha256(answer).hexdigest(), 1])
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
            repeated = {impl: [] for impl in impls}
            counts = {}
            if args.loop_ms and problem not in SHORTCUTS:
                counts = {impl: choose_iterations(impl, problem, size, args.timeout, args.loop_ms * 1e6, baseline)
                          for impl in impls}
            for pair in range(args.rounds):
                order = orders[pair % len(orders)]
                for pos, impl in enumerate(order, 1):
                    elapsed, answer = invoke(impl, problem, size, args.timeout)
                    if answer != baseline:
                        raise ValueError(f"{impl} {problem} {size} changed output")
                    writer.writerow([problem, tier, size, pair+1, pos, impl, elapsed, digest, 1])
                    samples[impl].append(elapsed / 1e6)
                for pos, impl in enumerate(order if counts else [], 1):
                    elapsed, answer = invoke(impl, problem, size, args.timeout, counts[impl])
                    if answer != baseline:
                        raise ValueError(f"{impl} {problem} {size} changed output when repeated")
                    writer.writerow([problem, tier, size, pair+1, pos, impl, elapsed, digest, counts[impl]])
                    repeated[impl].append(elapsed / 1e6)
            file.flush()
            summaries[problem, tier] = (size, [statistics.median(samples[impl]) for impl in impls])
            if counts:
                # The difference cancels launch, loading, and everything done only once.
                loops[problem, tier] = (size, [(statistics.median(repeated[impl]) - statistics.median(samples[impl]))
                                               / (counts[impl] - 1) for impl in impls])
            print(f"{len(summaries)}/{len(cases)} {problem} {tier}", flush=True)
    lines = ["# CLI benchmark results", "", " · ".join(host), "",
             f"Each cell reports the median wall time in milliseconds over {args.rounds} runs per implementation, "
             "with the ratio to the MPFR median in parentheses. Startup is the median time to print ten zeros, "
             "and every cell includes it. Every timed output matched byte for byte.", ""]
    if "mpfr-tuned" in impls:
        lines += ["MPFR uses the same source file as Arb, CLN, and libbf, with only standard full-precision calls. "
                  "MPFR (tuned) is the port of the competition programs, which use faster methods on some problems.", ""]
    if args.loop_ms:
        lines[-1:] = ["", "The second pair of tables in each tier times further answers in a running program. Each cell is "
                      "(T(N) − T(1)) / (N − 1), where T(N) is the median wall time to compute the answer N times in one "
                      f"process, over the same number of runs. N gives about {args.loop_ms:g} ms of extra work and is at least 2. "
                      "Libraries keep their cached constants, so C18 is a cache lookup in some of them, and so is most of C17 in mpmath. "
                      "These tables omit C10.", ""]
    for tier in args.tiers:
        rows = [(problem, *values) for (problem, t), values in sorted(summaries.items()) if t == tier]
        lines += [f"## {tier.capitalize()}", "",
                  "| Implementation | Startup, ms | Sum of medians, s | Geometric mean vs MPFR | Without C10 |", "|---|---:|---:|---:|---:|"]
        for i, impl in enumerate(impls):
            ratios = {p: v[i] / v[0] for p, _, v in rows}
            kept = [r for p, r in ratios.items() if p not in SHORTCUTS] or [float("nan")]
            lines.append(f"| {NAMES[impl]} | {statistics.median(startup[impl]):.1f} | {sum(v[i] for _, _, v in rows)/1000:.3f} | "
                         f"{statistics.geometric_mean(ratios.values()):.2f}× | {statistics.geometric_mean(kept):.2f}× |")
        lines += ["", "| Problem | Size | " + " | ".join(NAMES[impl] for impl in impls) + " |",
                  "|---|---:|" + "---:|" * len(impls)]
        lines += [f"| {p.upper()} | {n:,} | {v[0]:.3f} | " + " | ".join(f"{x:.3f} ({x/v[0]:.2f}×)" for x in v[1:]) + " |"
                  for p, n, v in rows]
        lines.append("")
        looped = [(problem, *values) for (problem, t), values in sorted(loops.items()) if t == tier]
        if looped:
            lines += loop_report(looped, impls)
    (args.output / "results.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
