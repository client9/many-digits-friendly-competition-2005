# Many Digits with Dashu

Run any of C01–C24 with the problem ID and the actual size. The executable
prints the competition answer followed by a newline.

```sh
cargo build --release --locked
./target/release/many-digits-dashu C01 10000
./target/release/many-digits-dashu C20 10
./target/release/many-digits-dashu C14 10 --printed
```

The suite uses [Dashu](https://github.com/cmpute/dashu) 0.6.5 for binary
floating-point and arbitrary-precision integer arithmetic. It follows the
same input and output conventions as the other suites, including C14’s two
index conventions. C15 uses Euler–Maclaurin summation and C18 uses binary
splitting of a central-binomial series for Catalan’s constant. Floating-point
results are checked by repeating the calculation at higher precision.

See the [benchmark instructions](../benchmark/README.md) for CPU-targeted
builds and the full three-way comparison.
