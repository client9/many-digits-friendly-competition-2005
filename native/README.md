# Many Digits with Arb, CLN, and libbf

One source file, `solvers.c`, implements C01–C24 for three arbitrary-precision
libraries. `backend.h` maps a small set of operations onto each library, which
is why the three share a directory. `arb/` and `cln/` hold only the built
program. `libbf/` also holds an unmodified copy of libbf 2025-06-03.

```sh
brew install flint cln
make -j4
make test
./arb/solver C01 10000
./cln/solver C20 10
./libbf/solver C14 10 --printed
```

On Debian or Ubuntu, install `libflint-dev libcln-dev`. Building Arb needs
FLINT 3 or later, which includes it. Build one backend with, for example,
`make libbf/solver`, which has no library dependencies. Sizes, output, and
C14's two index conventions follow the [MPFR version](../README.md).
Invalid arguments exit with status 2.

## How answers are checked

Arb tracks a rigorous error bound through each calculation. The program
raises the precision until that bound determines every printed digit.
CLN and libbf have no error bounds, so those builds calculate 10 guard digits
and retry at higher precision if the first eight are all 0 or all 9, like the
MPFR programs. C20 has no guard digits, so it tracks how much precision the
continued fraction has used. These are numerical safeguards, not a proof.

`make test` compares each backend with Table 1, with exact rational arithmetic
for C13, C14, C23, and C24, and with the other two backends.

## Performance notes

The shared source favors simple methods over the fastest ones. C16 and C20
work at full precision where the MPFR programs use small-integer operations and
Lehmer's method, and C21 runs every Newton step at full precision. Timings
for those problems reflect the algorithm as much as the library.
See the [benchmark](../benchmark/README.md).
