# Many Digits Friendly Competition 2005

The [MPFR solvers](mpfr/) cover C01 through C24 from section A.7 of
[the competition report](Many-Digits-Competition-Abstract.pdf). The
[original listings](mpfr/appendix-a7.txt) are extracted from pages 67–109
with page numbers removed. The C files are the runnable port.

## Build and run

Use a C11 compiler, Make, GMP, MPFR and MPFI. Python 3 runs the tests.
On macOS with Homebrew, run these commands from the repository root.

```sh
brew install gmp mpfr mpfi
cd mpfr
make -j4
make test
./c01 10
./c01 100000 > c01-100000.txt
```

On Debian or Ubuntu, install `build-essential libgmp-dev libmpfr-dev libmpfi-dev python3`
and follow the same steps starting with `cd mpfr`. Use `make PREFIX=/path/to/prefix`
for a custom library installation. Build just one program with `make c01`.

Pass the **actual size**, so the report's N = 1 means `10`. Each program
writes its answer to stdout with a trailing newline. Timing and precision
messages go to stderr. For example, `./c01 10` prints `5645109298`.

| Programs | Meaning of size | Output |
| --- | --- | --- |
| C01–C12, C17–C19, C21–C22 | Decimal places | Fractional digits, truncated |
| C13–C15 | Decimal places and problem parameter | Fractional digits of the size-dependent result |
| C16 | Nesting depth and digit count | Digits starting at the first nonzero fractional digit |
| C20 | One-based partial quotient index | One integer |
| C23, C24 | Matrix dimension, minimum 4 and 2 respectively | Ten significant digits of the absolute entry |

C14 defaults to the appendix's 100 × size recurrence steps, matching Table 1.
Use `./c14 10 --printed` for the problem statement's index size + 2.
The two answers at size 10 are `9999999999` and `8985176232`, respectively.

## Porting notes

The report omits three headers. This port supplies argument handling, timing
and decimal guard checks in `many.h`, and interval elimination in `gauss.h`.
C22 replaces the missing `crq.h` quadrature with termwise integration of the
Taylor series for sin(sin(sin(x))). C10 uses the exact identity in its source.
C14 evaluates the recurrence as a ratio of integer powers using GMP.

`make test` checks every answer in Table 1, runs all programs at size 100,
and exercises selected boundary cases. The guard-digit checks are numerical
safeguards, not a proof of every digit at arbitrary sizes. The shared parser
accepts up to 10,000,000. Start small, especially for C22 and C24. C22 takes
quadratic work in the number of series coefficients, and C24 uses quadratic
storage and cubic work in the dimension.

## Other implementations

- [malachite](malachite/README.md) — Rust with Malachite
- [dashu](dashu/README.md) — Rust with Dashu
- [native](native/README.md) — one C/C++ source built against Arb (FLINT), CLN, and libbf
- [python](python/README.md) — Python with mpmath, with or without gmpy2

## Benchmarks

The [CLI benchmark](benchmark/README.md) compares all the implementations
on two input sizes for every problem. See the
[six-way results](benchmark/six-way/results.md) for per-problem timings, and the
[extra-large results](benchmark/xlarge/results.md) for MPFR and Arb on bigger inputs.
mpmath was measured separately against MPFR on the [same cases](benchmark/mpmath/results.md)
and on [bigger inputs](benchmark/mpmath-xlarge/results.md).
