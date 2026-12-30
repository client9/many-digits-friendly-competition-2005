# Many Digits CLI benchmark

Measure how long a user waits for one complete answer from each shipped solver.
All implementations solve the same 48 cases across C01–C24: MPFR, Rust/Malachite,
Rust/Dashu, the [native](../native/) solvers built on Arb (FLINT), CLN, and libbf, and
[Python/mpmath](../python/) with and without gmpy2. Each problem has
a fixed large input and a medium input one quarter its size. The large inputs
were selected after pilot runs to keep the full suite practical on a laptop.
The results tables list every size. C14 uses the appendix convention.
An optional extra-large tier (`--tiers xlarge`) keeps process startup small for the
fastest libraries. It is practical for MPFR, Arb, and mpmath with gmpy2.

## Reproduce

From the repository root on the Apple M5 benchmark host, build every suite and run the Python 3.8+ harness.

```sh
make -C mpfr -B -j4 CFLAGS='-O3 -mcpu=apple-m5 -flto=thin -std=c11 -Wall -Wextra'
make -C native -B -j4 CFLAGS='-mcpu=apple-m5 -flto=thin' CXXFLAGS='-mcpu=apple-m5 -flto=thin'
for suite in malachite dashu; do
  CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_LTO=thin \
    CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 RUSTFLAGS='-C target-cpu=native' \
    cargo build --release --locked --manifest-path "$suite/Cargo.toml"
done
python3 -m venv python/.venv
python/.venv/bin/pip install -r python/requirements.txt
python3 benchmark/run.py --output benchmark/local-run
python3 benchmark/run.py --output benchmark/local-xlarge --impls arb mpmath-gmpy2 --tiers xlarge
```

Choose a fresh output directory for each run. The harness writes every timed
sample to `samples.csv` and a per-problem comparison to `results.md`.
Use `--impls` to run a subset; MPFR is always included as the baseline.
On another CPU, select its corresponding Clang target. The C flags apply to the solver executables. GMP, MPFR, MPFI, FLINT, and CLN use their installed Homebrew builds. libbf is compiled from the vendored source. Cargo compiles both Rust libraries and their dependencies from source.

The earlier reference run used the C Makefile's default optimization and the Rust
release profile with Malachite 0.15.0.

## Measurement

The harness first checks all 24 published size-10 answers for each
implementation. At each benchmark size, it warms up each executable once,
checks output format and agreement, and checks every subsequent answer
against the warm-up output. The CSV includes a SHA-256 digest of stdout,
including the final newline. The larger inputs use cross-implementation
agreement as their correctness check.

Cases run serially in a fixed shuffled order. Each case gets at least six measured
rounds in a balanced order: each implementation takes every position, and
follows every other implementation, equally often. Elapsed time
includes process launch, library initialization, calculation, precision
retries, decimal formatting, output through a pipe, and process exit.
Compilation, answer comparison, and report generation occur outside
the timed interval. Stderr goes to the null device.

Read the per-problem ratio as the implementation’s time divided by MPFR time. A ratio
above one favors MPFR. The geometric mean weights each problem equally.
The sum of medians estimates the time to solve each case in a tier once.
For millisecond-scale cases, startup and OS scheduling can account for a
substantial share of the time. This matters most for Python, which takes tens of
milliseconds to start. The harness measures startup separately with C10 at
size 10, but never subtracts it. The suites also use different algorithms
and precision checks on some problems, so these measurements apply to the
complete implementations.

C10 prints a proven constant string in every suite, so it measures output rather
than arithmetic. The summary therefore also gives the geometric mean without it.

## Interpreting the results

**Python pays for a new process on every answer.** A real Python application would
normally start once and do many calculations. Excluding C10, startup is this share of
mpmath's total time (sum of medians):

| Tier | mpmath + gmpy2 | mpmath, pure Python |
|---|---:|---:|
| Medium | 90% | 59% |
| Large | 46% | 9% |
| Extra-large | 2% | not run |

The medium tier therefore says little about mpmath inside a long-running program; use
the larger tiers for that. Calls from Python into GMP are not the main cost at these
sizes: in a separate in-process check, a multiplication took 17.8 µs through mpmath and
17.3 µs directly through gmpy2 at 33,000 bits (about 10,000 digits). At 1,000 bits, it
took 0.37 µs and 0.09 µs, so overhead does matter for small numbers.

**Dashu and libbf lose most of their time in transcendental functions**, not basic
arithmetic. These are the best times from a one-off in-process check at 10,000 digits,
with ratios to MPFR:

| Operation | MPFR | libbf | Dashu |
|---|---:|---:|---:|
| Multiply | 15 µs | 39 µs (2.6×) | 40 µs (2.7×) |
| Divide | 32 µs | 179 µs (5.6×) | 52 µs (1.6×) |
| exp | 1.5 ms | 16.7 ms (11×) | 16.2 ms (11×) |
| sin | 2.3 ms | 11.3 ms (5×) | 67.7 ms (29×) |
| atan | 2.4 ms | 57.2 ms (24×) | 555 ms (236×) |
| log | 1.0 ms | 51.7 ms (52×) | 1,673 ms (1,680×) |

Dashu 0.6.5 sums a series for `log` and `atan` with little argument reduction. Its `log`
also doubles the working precision for inputs below one, such as the √3 − 1 used here, so
that row is an unfavorable case. The solvers deliberately call each library's own
functions: computing `log` from `exp` by Newton's method would probably be faster in
Dashu, but would measure this repository's code instead of the library.

## Results

[Six-way timings](six-way/results.md) · [Six-way samples](six-way/samples.csv)

[mpmath timings](mpmath/results.md) · [mpmath samples](mpmath/samples.csv), measured
later with a fresh MPFR baseline. Compare them with the six-way run in milliseconds,
not through the MPFR ratios: short MPFR runs took about 1 ms longer when interleaved
with Python processes, which makes mpmath's ratios look smaller in that table.

[Extra-large mpmath timings](mpmath-xlarge/results.md) · [Extra-large mpmath samples](mpmath-xlarge/samples.csv)

[Extra-large MPFR and Arb timings](xlarge/results.md) · [Extra-large samples](xlarge/samples.csv)

[Earlier three-way timings](three-way/results.md) · [three-way samples](three-way/samples.csv)

[Earlier two-way AC-power timings](native-ac/results.md) · [AC-power samples](native-ac/samples.csv)

[Earlier reference timings](reference/results.md) · [Raw samples](reference/samples.csv)
