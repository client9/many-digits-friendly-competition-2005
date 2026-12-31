"""Check the Arb, CLN, libbf and MPFR solvers against Table 1, exact arithmetic and each other."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
BACKENDS = ("arb", "cln", "libbf", "mpfr")
# Table 1, page 13. The command-line size for N=1 is 10.
TABLE1 = """
5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014
""".split()
FIB = [0, 1]
while len(FIB) < 700:
    FIB.append(FIB[-1] + FIB[-2])


def execute(backend, *args):
    return subprocess.run([HERE / backend / "solver", *map(str, args)],
                          capture_output=True, text=True, timeout=60)


def fraction_digits(x, n):
    return str(x.numerator * 10**n // x.denominator % 10**n).zfill(n)


def leading_digits(x):
    x = abs(x)
    while x >= 10**10:
        x /= 10
    while x < 10**9:
        x *= 10
    return str(int(x))


def logistic(n):
    x = Fraction(1, 2)
    for _ in range(n):
        x = x * (1 - x) * Fraction(3999, 1000)
    return fraction_digits(x, n)


def recurrence(n, k):
    s = [6**i + 5**i + 3**i for i in (k, k + 1)]
    return fraction_digits(Fraction(s[1], s[0]), n)


def matrix(n, identity, row, column):
    """Entry of the inverse of [1/F(i+j-1)], plus the identity if requested. Indices are one-based."""
    a = [[Fraction(1, FIB[i + j + 1]) + (identity and i == j) for j in range(n)]
         + [Fraction(i == column - 1)] for i in range(n)]
    for k in range(n):
        pivot = next(i for i in range(k, n) if a[i][k])
        a[k], a[pivot] = a[pivot], a[k]
        for i in range(n):
            if i != k and a[i][k]:
                factor = a[i][k] / a[k][k]
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
    return leading_digits(a[row - 1][n] / a[row - 1][row - 1])


cases = [((f"c{i:02}", 10), answer) for i, answer in enumerate(TABLE1, 1)]
cases += [(("c14", 10, "--printed"), "8985176232"), (("C1", 10), TABLE1[0])]
cases += [(("c13", n), logistic(n)) for n in range(1, 11)]
cases += [(("c14", n), recurrence(n, 100 * n + 2)) for n in (1, 2, 7, 60)]
cases += [(("c14", n, "--printed"), recurrence(n, n + 2)) for n in (1, 2, 3, 60, 300)]
cases += [(("c23", n), matrix(n, False, n - 3, n - 1)) for n in range(4, 25)]
cases += [(("c24", n), matrix(n, True, n - 1, n)) for n in range(2, 25)]
# No exact reference here: the backends must agree with each other.
cases += [((f"c{i:02}", n), None) for i in range(1, 25) for n in (4, 37, 100)]
cases += [(("c23", 300), None), (("c24", 120), None)]
# Repeats reuse memory and cached constants, and must not change the answer.
cases += [((f"c{i:02}", 10, "--iterations", 3), answer) for i, answer in enumerate(TABLE1, 1)]
cases += [(("c14", 10, "--printed", "--iterations", 2), "8985176232")]


def check(case):
    args, expected = case
    for backend in BACKENDS:
        result = execute(backend, *args)
        assert result.returncode == 0, (backend, args, result.stderr)
        answer = result.stdout.removesuffix("\n")
        assert answer.isdigit(), (backend, args, answer)
        if args[0] != "c20":
            size = 10 if args[0] in ("c23", "c24") else args[1]
            assert len(answer) == size, (backend, args, answer)
        expected = expected or answer
        assert answer == expected, (backend, args, answer, expected)


with ThreadPoolExecutor(4) as pool:
    list(pool.map(check, cases))
for backend in BACKENDS:
    for args in ([], ["c01"], ["c01", ""], ["c01", "0"], ["c01", "-1"], ["c01", "+10"],
                 ["c01", " 10"], ["c01", "10x"], ["c01", "10000001"], ["c01", "9" * 30],
                 ["c", "10"], ["c00", "10"], ["c25", "10"], ["", "10"], ["c23", "3"],
                 ["c24", "1"], ["c01", "10", "--printed"], ["c14", "10", "--other"],
                 ["c01", "10", "--iterations"], ["c01", "10", "--iterations", "0"],
                 ["c01", "10", "--iterations", "2x"], ["c01", "--iterations", "2"]):
        result = execute(backend, *args)
        assert result.returncode == 2 and not result.stdout, (backend, args, result)
print(f"{len(cases)} cases passed on {', '.join(BACKENDS)}, plus argument checks.")
