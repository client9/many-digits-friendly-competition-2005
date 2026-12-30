# CLI benchmark results

macOS-27.2.1-arm64-arm-64bit-Mach-O · arm64 · 3.15.3 · Apple clang version 21.0.0 (clang-2100.4.1.1) · rustc 1.100.1 (20ddd0171 2026-11-25) · gmp 6.3.0, mpfi 1.5.5, mpfr 4.2.2 · Chip: Apple M5 · Memory: 24 GB

AC power was connected before and after the run. The AC Low Power Mode setting was off. Clang used `-O3 -mcpu=apple-m5 -flto=thin` for each C solver, linked to the Homebrew libraries listed above. Rust used optimization level 3, ThinLTO, one codegen unit, and `target-cpu=native` (Apple M5), with Malachite 0.15.0. All 576 output hashes also matched the previous run.

Each cell reports the median wall time in milliseconds over 6 runs per implementation. The ratio divides the Malachite median by the MPFR median. Every timed output matched byte for byte.

## Medium

Sum of problem medians in seconds — MPFR 0.083, Malachite 0.187. Geometric mean of the 24 ratios — 1.90×.

| Problem | Size | MPFR ms | Malachite ms | Ratio |
|---|---:|---:|---:|---:|
| C01 | 2,500 | 3.079 | 5.166 | 1.68× |
| C02 | 7,500 | 5.236 | 7.317 | 1.40× |
| C03 | 2,500 | 3.248 | 5.967 | 1.84× |
| C04 | 2,500 | 3.392 | 4.977 | 1.47× |
| C05 | 2,500 | 3.709 | 6.449 | 1.74× |
| C06 | 2,500 | 3.390 | 7.610 | 2.24× |
| C07 | 7,500 | 3.228 | 6.303 | 1.95× |
| C08 | 2,500 | 8.061 | 21.408 | 2.66× |
| C09 | 2,500 | 3.962 | 9.658 | 2.44× |
| C10 | 250,000 | 4.967 | 2.305 | 0.46× |
| C11 | 2,500 | 3.257 | 6.306 | 1.94× |
| C12 | 2,500 | 3.374 | 8.264 | 2.45× |
| C13 | 500 | 2.718 | 7.622 | 2.80× |
| C14 | 250 | 2.419 | 2.206 | 0.91× |
| C15 | 250 | 2.925 | 4.468 | 1.53× |
| C16 | 500 | 2.852 | 19.266 | 6.75× |
| C17 | 125 | 2.606 | 4.309 | 1.65× |
| C18 | 2,500 | 3.777 | 7.702 | 2.04× |
| C19 | 1,250 | 2.447 | 2.585 | 1.06× |
| C20 | 500 | 2.621 | 14.487 | 5.53× |
| C21 | 1,250 | 3.064 | 15.785 | 5.15× |
| C22 | 50 | 3.858 | 11.828 | 3.07× |
| C23 | 75 | 2.387 | 2.199 | 0.92× |
| C24 | 20 | 2.596 | 2.604 | 1.00× |

## Large

Sum of problem medians in seconds — MPFR 0.197, Malachite 1.997. Geometric mean of the 24 ratios — 5.09×.

| Problem | Size | MPFR ms | Malachite ms | Ratio |
|---|---:|---:|---:|---:|
| C01 | 10,000 | 11.098 | 40.660 | 3.66× |
| C02 | 30,000 | 8.888 | 35.120 | 3.95× |
| C03 | 10,000 | 6.776 | 22.551 | 3.33× |
| C04 | 10,000 | 7.073 | 15.574 | 2.20× |
| C05 | 10,000 | 6.801 | 24.189 | 3.56× |
| C06 | 10,000 | 9.643 | 47.694 | 4.95× |
| C07 | 30,000 | 7.140 | 27.879 | 3.90× |
| C08 | 10,000 | 12.626 | 39.712 | 3.15× |
| C09 | 10,000 | 10.038 | 39.901 | 3.98× |
| C10 | 1,000,000 | 12.336 | 2.587 | 0.21× |
| C11 | 10,000 | 11.652 | 41.920 | 3.60× |
| C12 | 10,000 | 8.827 | 38.851 | 4.40× |
| C13 | 2,000 | 10.696 | 166.998 | 15.61× |
| C14 | 1,000 | 2.762 | 2.591 | 0.94× |
| C15 | 1,000 | 4.991 | 52.888 | 10.60× |
| C16 | 2,000 | 6.496 | 531.941 | 81.89× |
| C17 | 500 | 2.704 | 20.165 | 7.46× |
| C18 | 10,000 | 11.244 | 40.175 | 3.57× |
| C19 | 5,000 | 2.544 | 7.579 | 2.98× |
| C20 | 2,000 | 3.272 | 349.454 | 106.78× |
| C21 | 5,000 | 6.113 | 196.864 | 32.20× |
| C22 | 200 | 23.913 | 214.621 | 8.98× |
| C23 | 300 | 2.584 | 5.839 | 2.26× |
| C24 | 80 | 7.198 | 31.613 | 4.39× |
