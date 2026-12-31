# Many Digits with mpmath

`solver.py` implements C01–C24 with [mpmath](https://mpmath.org) 1.4.1. mpmath does
its integer arithmetic with GMP when `gmpy2` is installed, and with Python
integers otherwise. Run these commands from the repository root.

```sh
python3 -m venv python/.venv
python/.venv/bin/pip install -r python/requirements.txt
python/.venv/bin/python python/test.py
python/.venv/bin/python python/solver.py C01 10000
python/.venv/bin/python python/solver.py C14 10 --printed
MPMATH_NOGMPY=1 python/.venv/bin/python python/solver.py C01 10000
```

The last command ignores `gmpy2`, which is how the benchmark measures the pure
Python version. Sizes, output, and C14's two index conventions follow the
[MPFR version](../README.md). Invalid arguments exit with status 2.

mpmath has no error bounds, so the solver calculates 10 guard digits and retries
at higher precision if the first eight are all 0 or all 9, like the MPFR programs.
C20 tracks how much precision the continued fraction has used instead. C14 and C23
use exact integers.
Most problems call mpmath's own functions, including zeta, digamma, and
Catalan's constant. C16, C20, and C21 use the same simple methods as the
[native](../native/README.md) solvers.
