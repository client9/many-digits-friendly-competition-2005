# Many Digits Friendly Competition 2005

Solvers for problems C01–C24 from section A.7 of
[the competition report](Many-Digits-Competition-Abstract.pdf):

- [mpfr](mpfr/): C with MPFR, tuned for each problem; a port of the report's
  [original listings](mpfr/appendix-a7.txt)
- [malachite](malachite/README.md): Rust with Malachite
- [dashu](dashu/README.md): Rust with Dashu
- [native](native/README.md): one C/C++ source built against Arb (FLINT), CLN, libbf, and MPFR
- [python](python/README.md): Python with mpmath, with or without gmpy2

The [benchmark](benchmark/README.md) compares them all.

## Build and run the MPFR solvers

You need a C11 compiler, Make, GMP, MPFR, and MPFI, plus Python 3 for the tests.

```sh
brew install gmp mpfr mpfi   # Debian/Ubuntu: build-essential libgmp-dev libmpfr-dev libmpfi-dev python3
cd mpfr
make -j4                     # add PREFIX=/path/to/prefix for a custom library location
make test
./c01 10                     # prints 5645109298
```

Pass the **actual size**, up to 10,000,000: the report's N = 1 means `10`. The answer goes
to stdout, and timing and precision messages go to stderr. Start small with C22 and C24,
whose work grows quadratically and cubically.

| Programs | Meaning of size | Output |
| --- | --- | --- |
| C01–C12, C17–C19, C21–C22 | Decimal places | Fractional digits, truncated |
| C13–C15 | Decimal places and problem parameter | Fractional digits of the size-dependent result |
| C16 | Nesting depth and digit count | Digits starting at the first nonzero fractional digit |
| C20 | One-based partial quotient index | One integer |
| C23, C24 | Matrix dimension, minimum 4 and 2 respectively | Ten significant digits of the absolute entry |

C14 runs the appendix's 100 × size recurrence steps, matching Table 1. Use
`./c14 10 --printed` for the problem statement's index, size + 2. The answers at size 10
are `9999999999` and `8985176232`.

In every language, a final `--iterations COUNT` computes the answer COUNT times in one
process and prints it once. The benchmark uses this to separate calculation from startup.

## Porting notes

- The report omits three headers. `many.h` supplies argument handling, timing, and guard
  checks, and `gauss.h` supplies interval elimination. C22 replaces the `crq.h` quadrature
  with termwise integration of the Taylor series for sin(sin(sin(x))).
- C10 uses the exact identity in its source. C14 evaluates the recurrence as a ratio of
  integer powers using GMP.
- `make test` checks every answer in Table 1, all programs at size 100, and selected
  boundary cases. Guard-digit checks are numerical safeguards, not proofs of every digit.
