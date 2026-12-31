# Many Digits in Rust

These programs implement C01–C24 from the 2005 competition using Malachite
0.15.0. Build with Rust 1.100 or later. Run these commands in this directory.

```sh
cargo build --release --locked
./target/release/c01 100000 > digits.txt
./target/release/c20 10
cargo run --release -- C14 10 --printed
cargo test --release --test answers
```

The individual executables and the `many-digits PROBLEM SIZE` command use
the same solvers. Pass the actual digit count, iteration parameter, partial
quotient index, or matrix dimension, as in the [C version](../README.md).
C14 defaults to the appendix convention. C23 requires size 4 or larger and
C24 requires size 2 or larger. Each successful invocation prints the answer
on one line.

The Rust implementations use Malachite integers, rationals, and binary
floats. C15 evaluates the harmonic sum using derivatives of log gamma,
C17 uses the Euler transform of the alternating zeta series, and C22
integrates the composed sine series term by term. C14 and C23 use exact
integers. Floating-point solvers calculate 10 guard digits and retry at higher
precision if the first eight are all 0 or all 9, like the MPFR programs. C20
tracks how much precision the continued fraction has used instead. Runtime
varies considerably by problem, particularly for the series integration in C22
and dense elimination in C24.
