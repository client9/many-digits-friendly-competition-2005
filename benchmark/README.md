# Many Digits CLI benchmark

Eight configurations solve C01–C24 with the same methods where their libraries allow, at
two sizes, large and medium (a quarter of large): the [native](../native/) solvers (MPFR,
Arb, CLN, libbf), Rust with [Malachite](../malachite/) and [Dashu](../dashu/), and
[Python/mpmath](../python/) with and without gmpy2. "MPFR (tuned)" is the port of the
[competition programs](../mpfr/), which use faster methods on some problems. All answers
agree.

## Results

Geometric mean of time divided by plain MPFR's; lower is better. "One answer" is a complete
command-line run, including startup. "Each further answer" is the cost of repeating the
calculation in a running program. The last column covers only the 11 problems that mostly
call library functions such as `exp` and `sin` (C01–C09, C11, C12).

| Implementation | Startup | One answer, medium | One answer, large | Each further answer, medium | Each further answer, large | Further, large, functions only |
|---|---:|---:|---:|---:|---:|---:|
| Arb | 3.6 ms | 1.25× | 0.94× | 0.47× | 0.48× | 0.43× |
| MPFR (tuned) | 2.5 ms | 0.98× | 0.78× | 0.73× | 0.66× | 1.03× |
| MPFR | 2.5 ms | 1.00× | 1.00× | 1.00× | 1.00× | 1.00× |
| mpmath + gmpy2 | 49.3 ms | 14.70× | 7.28× | 1.61× | 1.44× | 0.97× |
| Malachite | 2.3 ms | 1.14× | 1.58× | 1.80× | 1.86× | 1.62× |
| CLN | 2.7 ms | 1.26× | 1.77× | 2.29× | 2.80× | 2.70× |
| libbf | 2.1 ms | 1.97× | 4.24× | 6.06× | 7.00× | 11.51× |
| Dashu | 2.3 ms | 1.98× | 5.74× | 5.75× | 10.09× | 30.08× |
| mpmath, pure Python | 32.6 ms | 11.67× | 11.98× | 8.14× | 11.60× | 12.67× |

Measured on an Apple M5 with 18 runs per case. The means leave out C10, which only prints
a constant. The further-answer means also leave out C17 and C18, which cached constants
make little more than a lookup in some libraries.

Details: [per-problem timings](results/results.md) · [samples](results/samples.csv)

At extra-large sizes, each further answer averages 0.54× MPFR for Arb, 0.57× for
MPFR (tuned), and 1.60× for mpmath + gmpy2
([timings](results-xlarge/results.md) · [samples](results-xlarge/samples.csv)).

## Interpreting the results

- **Arb is fastest in a running program**, but not for a single short answer: see
  [Why Arb is fast](#why-arb-is-fast).
- **The functions-only column is the best guide to the libraries.** Tuned and plain MPFR
  are nearly equal there, so tuning does not affect it.
- **Tuning:** the MPFR (tuned) programs gain most on C16, C19, C20, and C21, by up to 41×
  at the large size, and lose on a few others.
- **Small numbers:** plain MPFR stores constants such as 3999 at full precision, while Arb,
  libbf, Dashu, and mpmath store them compactly. That slows MPFR on problems with many
  small factors, such as C13 and C16. MPFR users can avoid it with calls like `mpfr_mul_ui`.
- **mpmath:** startup is 99% of the gmpy2 version's one-answer time at medium size and
  72% at large (81% and 24% for pure Python). Use the further-answer columns for a
  long-running Python program.
- **Missing functions:** Malachite, Dashu, and libbf have no zeta or digamma function, so
  C15 and C17 use hand-written series there. CLN has zeta but not digamma. Dashu and libbf
  also lack Catalan's constant (C18).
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

### Why Arb is fast

Arb's lead comes from its transcendental functions once their constants are cached. Its
multiplication, division, and square root take about the same time as MPFR's. A one-off
in-process check at 10,000 digits, using √2 as the input:

| Operation | MPFR, first call | Arb, first call | MPFR, repeat | Arb, repeat |
|---|---:|---:|---:|---:|
| exp | 1.5 ms | 2.0 ms | 1.5 ms | 0.5 ms (0.33×) |
| log | 2.6 ms | 2.1 ms | 1.0 ms | 0.6 ms (0.56×) |
| sin | 2.8 ms | 2.2 ms | 2.3 ms | 0.6 ms (0.25×) |
| atan | 3.0 ms | 2.4 ms | 2.5 ms | 0.7 ms (0.29×) |

- **Cached constants:** above about 2,000 bits, Arb uses stored logarithms of small primes
  and similar constants to shrink the input, so its series need fewer terms. The first call
  must compute those constants, so Arb gains little there. This and its extra 1 ms of
  startup are why it is close to MPFR in the one-answer columns.
- **Digamma:** C15 is Arb's largest gain, at 0.07× MPFR's time.
- **Very large sizes:** FLINT, the library containing Arb, has its own fast multiplication.
  It took 0.75× MPFR's time at 100,000 digits and 0.61× at a million.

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
python3 benchmark/run.py --output benchmark/local-xlarge --impls mpfr-tuned arb mpmath-gmpy2 --tiers xlarge
```

The full run takes about half an hour and writes `results.md` and `samples.csv`. Use a
fresh output directory each time. On another CPU, change the `-mcpu` target. libbf and
the Rust libraries are compiled from source; the other C and C++ libraries are the
installed Homebrew builds.

- `--impls` and `--problems` run a subset. Plain MPFR is always included.
- `--tiers xlarge` runs the extra-large sizes, practical for MPFR, Arb, and mpmath + gmpy2.
- `--loop-ms 0` skips the further-answer timings.

## Method

- **Correctness:** the harness checks the 24 published size-10 answers, then requires
  every timed output to match across implementations.
- **Precision:** the solvers calculate once at about the precision needed plus 10 guard
  digits, and retry only if those are nearly all 0s or 9s. Arb retries if its error bound
  does not settle every digit.
- **Order:** cases run one at a time in a fixed shuffled order. Within each case, every
  implementation takes each position, and follows each other one, equally often.
- **One answer:** wall time from process launch to exit, including precision retries and
  formatting. Startup is measured with C10 at size 10 and never subtracted.
- **Each further answer:** (T(N) − T(1)) / (N − 1), using the solvers' `--iterations N`
  option. N gives about 100 ms of extra work and is at least 2.
- **Caching:** libraries keep cached constants between iterations. C18 becomes a lookup
  in MPFR, Arb, CLN, and mpmath, and C17 mostly one in mpmath. The Dashu solver uses
  Dashu's plain float type, which recomputes constants each time.
