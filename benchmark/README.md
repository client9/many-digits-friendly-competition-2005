# Many Digits CLI benchmark

Eight implementations solve C01–C24 at two sizes, large and medium (a quarter of large):
MPFR, Rust with [Malachite](../malachite/) and [Dashu](../dashu/), the
[native](../native/) solvers (Arb, CLN, libbf), and [Python/mpmath](../python/) with and
without gmpy2. All answers agree.

## Results

Geometric mean of time divided by MPFR's; lower is better. "One answer" is a complete
command-line run, including startup. "Each further answer" is the cost of repeating the
calculation in a running program.

| Implementation | Startup | One answer, medium | One answer, large | Each further answer, medium | Each further answer, large |
|---|---:|---:|---:|---:|---:|
| MPFR | 2.5 ms | 1.00× | 1.00× | 1.00× | 1.00× |
| Arb | 3.4 ms | 1.30× | 1.44× | 0.86× | 1.05× |
| mpmath + gmpy2 | 47.9 ms | 15.35× | 12.33× | 5.71× | 7.08× |
| Malachite | 2.2 ms | 1.95× | 5.57× | 9.63× | 13.01× |
| CLN | 2.7 ms | 2.10× | 6.25× | 10.60× | 15.34× |
| libbf | 2.0 ms | 4.26× | 14.84× | 28.02× | 34.66× |
| mpmath, pure Python | 31.6 ms | 15.04× | 32.52× | 37.56× | 66.48× |
| Dashu | 2.2 ms | 4.26× | 24.23× | 32.06× | 78.51× |

Measured on an Apple M5 with 8 runs per case. The means leave out C10, which only prints
a constant. The further-answer means also leave out C17 and C18, which cached constants
make little more than a lookup in some libraries.

Details: [per-problem timings](eight-way/results.md) · [samples](eight-way/samples.csv)

At extra-large sizes, one answer averages 1.64× MPFR for
[Arb](xlarge/results.md) ([samples](xlarge/samples.csv)) and 11.07× for
[mpmath + gmpy2](mpmath-xlarge/results.md) ([samples](mpmath-xlarge/samples.csv)),
measured in separate runs.

## Interpreting the results

- **mpmath:** startup is 89% of the gmpy2 version's one-answer time at medium size and
  45% at large (57% and 9% for pure Python). Use the further-answer columns for a
  long-running Python program. Calls from Python into GMP add little at these sizes.
- **Higher further-answer ratios:** startup makes up much of MPFR's own one-answer time,
  which hides its lead. The other libraries do not slow down in a running program.
- **Algorithms:** the MPFR programs use faster methods for C16, C20, and C21, so those
  gaps are not purely about the libraries.
- **Dashu and libbf:** most of their time goes to transcendental functions, not basic
  arithmetic, as this one-off in-process check at 10,000 digits shows:

| Operation | MPFR | libbf | Dashu |
|---|---:|---:|---:|
| Multiply | 15 µs | 39 µs (2.6×) | 40 µs (2.7×) |
| Divide | 32 µs | 179 µs (5.6×) | 52 µs (1.6×) |
| exp | 1.5 ms | 16.7 ms (11×) | 16.2 ms (11×) |
| sin | 2.3 ms | 11.3 ms (5×) | 67.7 ms (29×) |
| atan | 2.4 ms | 57.2 ms (24×) | 555 ms (236×) |
| log | 1.0 ms | 51.7 ms (52×) | 1,673 ms (1,680×) |

Dashu sums a series for `log` and `atan` with little argument reduction. The `log` input,
√3 − 1, is an unfavorable case because Dashu doubles the working precision below one.

## Reproduce

From the repository root, with Python 3.8 or later:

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

The full run takes about half an hour and writes `results.md` and `samples.csv`. Use a
fresh output directory each time. On another CPU, change the `-mcpu` target. libbf and
the Rust libraries are compiled from source; the other C and C++ libraries are the
installed Homebrew builds.

- `--impls` and `--problems` run a subset. MPFR is always included.
- `--tiers xlarge` runs the extra-large sizes, practical for MPFR, Arb, and mpmath + gmpy2.
- `--loop-ms 0` skips the further-answer timings.

## Method

- **Correctness:** the harness checks the 24 published size-10 answers, then requires
  every timed output to match across implementations.
- **Order:** cases run one at a time in a fixed shuffled order. Within each case, every
  implementation takes each position, and follows each other one, equally often.
- **One answer:** wall time from process launch to exit, including precision retries and
  formatting. Startup is measured with C10 at size 10 and never subtracted.
- **Each further answer:** (T(N) − T(1)) / (N − 1), using the solvers' `--iterations N`
  option. N gives about 100 ms of extra work and is at least 2.
- **Caching:** libraries keep cached constants between iterations. C18 becomes a lookup
  in MPFR, Arb, CLN, and mpmath, and C17 mostly one in mpmath. The Dashu solver uses
  Dashu's plain float type, which recomputes constants each time.
