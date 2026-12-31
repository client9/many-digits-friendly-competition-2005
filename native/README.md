# Many Digits with Arb, CLN, libbf, and MPFR

One source file, `solvers.c`, implements C01–C24 for four arbitrary-precision
libraries. `backend.h` maps a small set of operations onto each library, which
is why they share a directory. `arb/`, `cln/`, and `mpfr/` hold only the built
program. `libbf/` also holds an unmodified copy of libbf 2025-06-03.

```sh
brew install flint cln mpfr
make -j4
make test
./arb/solver C01 10000
./cln/solver C20 10
./libbf/solver C14 10 --printed
./mpfr/solver C01 10000
```

On Debian or Ubuntu, install `libflint-dev libcln-dev libmpfr-dev`. Building Arb needs
FLINT 3 or later, which includes it. Build one backend with, for example,
`make libbf/solver`, which has no library dependencies. Sizes, output, and
C14's two index conventions follow the [tuned MPFR version](../README.md).
Invalid arguments exit with status 2.

## How answers are checked

Arb tracks a rigorous error bound through each calculation. The program
raises the precision until that bound determines every printed digit.
CLN, libbf, and MPFR do not bound the error of a whole calculation, so those
builds calculate 10 guard digits and retry at higher precision if the first
eight are all 0 or all 9, like the tuned MPFR programs. C20 has no guard digits,
so it tracks how much precision the continued fraction has used. These are
numerical safeguards, not a proof.

`make test` compares each backend with Table 1, with exact rational arithmetic
for C13, C14, C23, and C24, and with the other backends.

## Performance notes

The shared source favors simple methods over the fastest ones. C16 and C20
work at full precision where the [tuned MPFR programs](../mpfr/) use small-integer
operations and Lehmer's method, and C21 runs every Newton step at full precision.
The MPFR backend makes only the standard full-precision calls, so it gives a
like-for-like comparison with the other libraries.
See the [benchmark](../benchmark/README.md).
