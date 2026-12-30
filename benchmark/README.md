# Many Digits CLI benchmark

Measure how long a user waits for one complete answer from each shipped solver.
All three implementations solve the same 48 cases across C01–C24. Each problem has
a fixed large input and a medium input one quarter its size. The large inputs
were selected after pilot runs to keep the full suite practical on a laptop.
The results tables list every size. C14 uses the appendix convention.

## Reproduce

From the repository root on the Apple M5 benchmark host, build all three suites and run the Python 3.8+ harness.

```sh
make -C mpfr -B -j4 CFLAGS='-O3 -mcpu=apple-m5 -flto=thin -std=c11 -Wall -Wextra'
for suite in malachite dashu; do
  CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_LTO=thin \
    CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 RUSTFLAGS='-C target-cpu=native' \
    cargo build --release --locked --manifest-path "$suite/Cargo.toml"
done
python3 benchmark/run.py --output benchmark/local-run
```

Choose a fresh output directory for each run. The harness writes every timed
sample to `samples.csv` and a per-problem comparison to `results.md`.
On another CPU, select its corresponding Clang target. The C flags apply to the solver executables. GMP, MPFR, and MPFI use their installed Homebrew builds. Cargo compiles both Rust libraries and their dependencies from source.

The earlier reference run used the C Makefile's default optimization and the Rust
release profile with Malachite 0.15.0.

## Measurement

The harness first checks all 24 published size-10 answers for each
implementation. At each benchmark size, it warms up each executable once,
checks output format and agreement, and checks every subsequent answer
against the warm-up output. The CSV includes a SHA-256 digest of stdout,
including the final newline. The larger inputs use cross-implementation
agreement as their correctness check.

Cases run serially in a fixed shuffled order. Each case gets six measured
rounds, one for each permutation of the three implementations. Elapsed time
includes process launch, library initialization, calculation, precision
retries, decimal formatting, output through a pipe, and process exit.
Compilation, answer comparison, and report generation occur outside
the timed interval. Stderr goes to the null device.

Read the per-problem ratio as the corresponding Rust implementation’s time divided by MPFR time. A ratio
above one favors MPFR. The geometric mean weights each problem equally.
The sum of medians estimates the time to solve each case in a tier once.
For millisecond-scale cases, startup and OS scheduling can account for a
substantial share of the time. The suites also use different algorithms
and precision checks on some problems, so these measurements apply to the
complete implementations.

[Three-way timings](three-way/results.md) · [Three-way samples](three-way/samples.csv)

[Earlier two-way AC-power timings](native-ac/results.md) · [AC-power samples](native-ac/samples.csv)

[Earlier reference timings](reference/results.md) · [Raw samples](reference/samples.csv)
