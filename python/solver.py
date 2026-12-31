"""Print one Many Digits answer using mpmath: solver.py C01..C24 SIZE [--printed for C14] [--iterations COUNT]."""
import math
import sys

from mpmath import mp, mpf
from mpmath.libmp import MPZ

USAGE = """Usage: solver.py C01..C24 SIZE [--printed for C14] [--iterations COUNT]
SIZE and COUNT are 1..10000000. SIZE is at least 4 for C23 and 2 for C24."""

# Extra digits computed to show that the printed ones are settled.
GUARD = 10


def settle(digits):
    """Drop the guard digits, and say whether the rest are settled.

    They are unless the guard digits are all 0 or all 9, where a small error could carry
    into the printed digits. The last two are ignored because rounding errors may
    already have changed them."""
    return digits[:-GUARD], digits[-GUARD:-2] not in ("0" * (GUARD - 2), "9" * (GUARD - 2))


def fraction_digits(x, n):
    """First n decimals of |x|, truncated."""
    man, exp = abs(x).man_exp
    scale = MPZ(10)**n
    scaled = man * scale
    scaled = scaled << exp if exp >= 0 else scaled >> -exp
    return str(scaled % scale).zfill(n)


def leading_digits(x, n):
    """First n significant digits of |x|, truncated."""
    shift = n + 2 - math.floor(mp.mag(x) * math.log10(2))
    return str(int(abs(x) * mpf(10)**shift))[:n]


def recurrence(n, printed):
    """Digits of 6-d, where d=(5^k+3*3^k)/(6^k+5^k+3^k) is in (0,1).

    10^n*d is not an integer, so the digits of 6-d are the nines' complement of d's."""
    k = (n if printed else 100 * n) + 2
    a, b, c = mpf(3)**k, mpf(5)**k, mpf(6)**k
    d = (b + 3 * a) / (a + b + c)
    if mp.mag(d) < -4 * n:  # 0 < d < 10^-n
        return "9" * n, True
    digits, settled = settle(fraction_digits(d, n + GUARD))
    return digits.translate(str.maketrans("0123456789", "9876543210")), settled


def compose(u):
    """Odd Taylor coefficients of sin(u), from y'=u'cos(u) and z'=-u'sin(u)."""
    du, y, z = [], [], [mpf(1)]
    for i, coefficient in enumerate(u):
        du.append(coefficient * (2 * i + 1))
        if i:
            z.append(-mp.fdot(du[:i], y[::-1]) / (2 * i))
        y.append(mp.fdot(du, z[::-1]) / (2 * i + 1))
    return y


def integral():
    """Integrate sin(sin(sin(x))) over [0,1] term by term. The tail is below 2^(28-2*count)."""
    a = [mpf(1)]
    for i in range(1, mp.prec // 2 + 20):
        a.append(-a[-1] / (2 * i * (2 * i + 1)))
    a = compose(compose(a))
    return mp.fsum(x / (2 * i + 2) for i, x in enumerate(a))


def fibonomial(n):
    """The C23 entry, as a product of Fibonacci numbers."""
    fib = [mpf(0), mpf(1)]
    while len(fib) < 2 * n:
        fib.append(fib[-1] + fib[-2])
    top = bottom = mpf(1)
    for x in fib[n - 1:2 * n - 5]:
        top *= x
    for x in fib[1:n - 3]:
        bottom *= x
    value = (top / bottom)**2 / 2 * fib[2 * n - 4]
    for x in fib[2 * n - 5:2 * n - 1]:
        value *= x
    return value


def matrix_entry(n):
    """Solve (I+X)v=e_n by elimination and return v_(n-1)."""
    fib = [MPZ(0), MPZ(1)]
    while len(fib) < 2 * n:
        fib.append(fib[-1] + fib[-2])
    rows = [[1 / mpf(fib[i + j + 1]) + (i == j) for j in range(n)] + [mpf(i == n - 1)]
            for i in range(n)]
    for k in range(n - 1):
        pivot = rows[k]
        for row in rows[k + 1:]:
            factor = row[k] / pivot[k]
            for j in range(k + 1, n + 1):
                row[j] -= factor * pivot[j]
    last = rows[-1][n] / rows[-1][n - 1]
    row = rows[-2]
    return (row[n] - row[n - 1] * last) / row[n - 2]


def partial_quotient(x, n):
    """The nth partial quotient of x, and whether the precision was enough.

    An error in x grows with the square of the convergent's denominator q. Continue two
    quotients past the answer: a misread quotient makes one of the next two enormous,
    which fails the check."""
    answer, ratio, growth = None, math.inf, 0
    for k in range(1, n + 3):
        if not x:
            return answer, False
        x = 1 / x
        quotient = int(x)
        if quotient >= 2**60:
            return answer, False
        ratio = quotient + 1 / ratio
        growth += 2 * math.log2(ratio)
        if growth + 48 > mp.prec:
            return answer, False
        if k == n:
            answer = str(quotient)
        x -= quotient
    return answer, True


def solve(problem, n, printed=False):
    """Return the digits and whether they are settled at this precision."""
    one = mpf(1)
    match problem:
        case 1:
            x = mp.sin(mp.tan(mp.cos(one)))
        case 2:
            x = mp.sqrt(mp.e / mp.pi)
        case 3:
            x = mp.sin((mp.e + 1)**3)
        case 4:
            x = mp.exp(mp.pi * mp.sqrt(2011))
        case 5:
            x = mp.exp(mp.exp(mp.exp(one / 2)))
        case 6:
            x = mp.atanh(1 / mp.pi)
            for _ in range(3):
                x = mp.atanh(1 - x)
        case 7:
            x = (+mp.pi)**1000
        case 8:
            with mp.extraprec(120680):
                angle = mpf(6)**46656  # exact, and mpmath reduces it exactly
            x = mp.sin(angle)
        case 9:
            x = mp.sin(10 * mp.atan(mp.tanh(mp.pi * mp.sqrt(2011) / 3)))
        case 11:
            x = mp.tan(mp.sqrt(2)) + mp.atanh(mp.sin(one))
        case 12:
            x = mp.asin(mp.exp(-2)) + mp.asinh(mp.exp(2))
        case 13:
            x = one / 2
            for _ in range(n):
                x = x * (1 - x) * 3999 / 1000
        case 14:
            return recurrence(n, printed)
        case 15:
            m = 10 * n
            x = mp.digamma(m * m + 1) - mp.digamma(m)
        case 16:
            x = one
            for k in range(n, 0, -1):
                x = (x * (mpf(k) / (2 * k + 1))**3 + (21 * k - 8)) / 8
            return settle(leading_digits(mp.pi**2 / 6 - x, n + GUARD))
        case 17:
            a, b = mp.pi**2 / 6, mp.zeta(3)
            x = 4 * a * b - 4 * a - 2 * b + 2 * mp.zeta(5)
        case 18:
            x = +mp.catalan
        case 19:
            x, k = mpf(0), 1
            while k**3 < mp.prec:
                x += mpf(7)**-(k**3 + 1)
                k += 1
        case 20:
            return partial_quotient(mp.sin(2 * mp.pi / 17), n)
        case 21:
            x, bits = one, 1
            while bits < 8 * mp.prec:
                c, s = mp.cos_sin(x)
                y = mp.exp(c)
                x -= (x - y) / (1 + y * s)
                bits *= 2
        case 22:
            x = integral()
        case 23:
            return settle(leading_digits(fibonomial(n), 10 + GUARD))
        case 24:
            return settle(leading_digits(matrix_entry(n), 10 + GUARD))
    return settle(fraction_digits(x, n + GUARD))


def answer(problem, n, printed):
    if problem == 10:
        return "0" * n
    if problem >= 23:
        mp.prec = 100  # ten digits, and C24 is well conditioned at any dimension
    elif problem == 20:
        mp.prec = (n * 345 + 99) // 100 + 100
    else:
        # Each decimal digit takes log2(10) < 3.322 bits. The rest covers the guard digits,
        # rounding errors, and integer parts or cancellation in some problems.
        extra = {4: 220, 7: 1700, 9: 320, 13: 2 * n, 16: 6 * n}
        mp.prec = (n * 3322 + 999) // 1000 + 64 + extra.get(problem, 0)
    previous = None
    while True:
        result, settled = solve(problem, n, printed)
        # Agreement settles an answer that really does continue in 0s or 9s, such as
        # the exact integers in small C23 cases.
        if settled or (result and result == previous):
            return result
        previous = result
        mp.prec += mp.prec // 4 + 32


def whole_number(s):
    return int(s) if s.isascii() and s.isdigit() and len(s) < 10 else 0


def main():
    sys.set_int_max_str_digits(0)
    args = sys.argv[1:]
    count = 1
    if len(args) > 3 and args[-2] == "--iterations":
        count = whole_number(args[-1])
        args = args[:-2]
    problem = whole_number(args[0][args[0][:1] in ("C", "c"):]) if len(args) > 1 else 0
    n = whole_number(args[1]) if len(args) > 1 else 0
    printed = problem == 14 and args[2:] == ["--printed"]
    minimum = {23: 4, 24: 2}.get(problem, 1)
    if not 1 <= problem <= 24 or not minimum <= n <= 10_000_000 or not 1 <= count <= 10_000_000 or len(args) != 2 + printed:
        print(USAGE, file=sys.stderr)
        sys.exit(2)
    # Repeats keep mpmath's cached constants, as a long-running program would.
    for _ in range(count - 1):
        answer(problem, n, printed)
    print(answer(problem, n, printed))


if __name__ == "__main__":
    main()
