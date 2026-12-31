use dashu::base::{Abs, UnsignedAbs};
use dashu::{Natural as N, Real as F};
fn number(x: usize, p: usize) -> F {
    F::from(x).with_precision(p).value()
}
fn from_nat(x: &N, p: usize) -> F {
    F::from(x.clone()).with_precision(p).value()
}
fn dec(n: usize) -> N {
    N::from(10u8).pow(n)
}
fn floor(x: &F) -> N {
    x.trunc().to_int().value().unsigned_abs()
}
fn pad_digits(x: N, n: usize) -> String {
    let s = x.to_string();
    "0".repeat(n - s.len()) + &s
}
fn fraction(x: F, n: usize) -> String {
    let (mantissa, e) = x.into_repr().into_parts();
    let scale = dec(n);
    let value = mantissa.unsigned_abs() * &scale;
    let scaled = if e < 0 {
        value >> e.unsigned_abs()
    } else {
        value << e as usize
    };
    pad_digits(scaled % scale, n)
}
// Scale by a power of ten estimated from the binary exponent.
fn significant(x: F, n: usize, p: usize) -> String {
    let exponent = x.repr().exponent() + x.repr().digits() as isize;
    let shift = n as isize + 2 - (exponent as f64 * std::f64::consts::LOG10_2).floor() as isize;
    let factor = power(number(10, p), shift.unsigned_abs(), p);
    let scaled = if shift >= 0 {
        x.abs() * factor
    } else {
        x.abs() / factor
    };
    floor(&scaled).to_string()[..n].to_string()
}
// Binary splitting for sum 1/((2k+1)^2 binomial(2k,k)).
fn catalan(p: usize) -> F {
    fn split(a: usize, b: usize) -> (N, N, N) {
        if b - a == 1 {
            let q = N::from(2 * (2 * a + 3).pow(2));
            return (N::from(2 * a + 1) * N::from(a + 1), q.clone(), q);
        }
        let mid = (a + b) / 2;
        let (l, d, t) = split(a, mid);
        let (r, e, u) = split(mid, b);
        let sum = t * &e + &l * u;
        (l * r, d * e, sum)
    }
    let (_, d, t) = split(0, p / 2 + 4);
    (F::pi(p) * (number(2, p) + number(3, p).sqrt()).ln()
        + number(3, p) * from_nat(&t, p) / from_nat(&d, p))
        >> 3isize
}
// Euler-Maclaurin expansion for psi(b)-psi(a). Coefficients are
// B_(2k)/(2k)! from the differential equation for coth(x/2).
fn harmonic_range(m: usize, p: usize) -> F {
    let f = |x| number(x, p);
    // Shift small arguments upward so the asymptotic terms reach the target.
    let end = m * m + 1;
    let start = (p / 4 + 8).max(m).min(end);
    let prefix = (m..start).fold(f(0), |sum, k| sum + f(1) / f(k));
    if start == end {
        return prefix;
    }
    let a = f(start);
    let b = f(end);
    let mut sum = (&b / &a).ln() + (f(1) / &a - f(1) / &b) / f(2);
    let aa = &a * &a;
    let bb = &b * &b;
    let mut ap = f(1) / &aa;
    let mut bp = f(1) / &bb;
    let mut coefficients = vec![f(0), f(1) / f(12)];
    let threshold = f(1) >> p as isize;
    for k in 1usize.. {
        if k > 1 {
            let mut c = f(0);
            for i in 1..k {
                c -= &coefficients[i] * &coefficients[k - i];
            }
            coefficients.push(c / f(2 * k + 1));
        }
        let term = &coefficients[k] * (&ap - &bp);
        sum += &term;
        if term.abs() < threshold {
            return prefix + sum;
        }
        let factor = f(2 * k) * f(2 * k + 1);
        ap = ap * &factor / &aa;
        bp = bp * factor / &bb;
    }
    unreachable!()
}
// Extra digits computed to show that the printed ones are settled.
const GUARD: usize = 10;
// Drop the guard digits. The answer is settled unless they are all 0 or all 9,
// where a small error could carry into the printed digits. The last two are
// ignored because rounding errors may already have changed them.
fn settle(mut digits: String) -> (String, bool) {
    let n = digits.len() - GUARD;
    let guard = &digits[n..n + GUARD - 2];
    let settled = guard.bytes().any(|c| c != b'0') && guard.bytes().any(|c| c != b'9');
    digits.truncate(n);
    (digits, settled)
}
fn power(mut x: F, mut k: usize, p: usize) -> F {
    let mut y = number(1, p);
    while k > 0 {
        if k % 2 == 1 {
            y *= &x;
        }
        k /= 2;
        if k > 0 {
            x = &x * &x;
        }
    }
    y
}
// Euler's transform of the alternating eta series. Combining equal terms
// gives weights equal to cumulative binomial coefficients divided by 2^p.
fn zeta(s: usize, p: usize) -> F {
    let mut weight = N::from(1u8) << p;
    let mut choose = N::from(1u8);
    let mut sum = number(0, p);
    for k in 0..p {
        weight -= &choose;
        let term = from_nat(&weight, p) / power(number(k + 1, p), s, p);
        if k % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
        choose = choose * N::from(p - k) / N::from(k + 1);
    }
    (sum >> p as isize) / (number(1, p) - (number(1, p) >> (s - 1) as isize))
}
// Odd coefficients of sin(u). Differentiate sin(u) and cos(u) together.
fn compose(mut u: Vec<F>, p: usize) -> Vec<F> {
    let mut sin = Vec::<F>::new();
    let mut cos = vec![number(1, p)];
    for i in 0..u.len() {
        u[i] *= number((2 * i + 1) as usize, p);
        if i > 0 {
            let mut a = number(0, p);
            for j in 0..i {
                a -= &u[j] * &sin[i - 1 - j];
            }
            cos.push(a / number((2 * i) as usize, p));
        }
        let mut a = number(0, p);
        for j in 0..=i {
            a += &u[j] * &cos[i - j];
        }
        sin.push(a / number((2 * i + 1) as usize, p));
    }
    sin
}
fn integral(p: usize) -> F {
    let mut a = vec![number(1, p)];
    for i in 1..p / 2 + 20 {
        a.push(-a.last().unwrap() / number(2 * i, p) / number(2 * i + 1, p));
    }
    compose(compose(a, p), p)
        .into_iter()
        .enumerate()
        .rev()
        .fold(number(0, p), |s, (i, x)| {
            s + x / number((2 * i + 2) as usize, p)
        })
}
fn fibonomial(n: usize, p: usize) -> F {
    let mut fib = vec![number(0, p), number(1, p)];
    for i in 2..2 * n {
        fib.push(&fib[i - 1] + &fib[i - 2]);
    }
    let product = |range: std::ops::RangeInclusive<usize>| {
        range.map(|i| &fib[i]).fold(number(1, p), |a, b| a * b)
    };
    let ratio = product(n - 1..=2 * n - 6) / product(1..=n - 4);
    (&ratio * &ratio * product(2 * n - 5..=2 * n - 2) * &fib[2 * n - 4]) >> 1isize
}
fn matrix(n: usize, p: usize) -> F {
    let mut fib = vec![N::from(0u8), N::from(1u8)];
    for i in 2..2 * n {
        fib.push(&fib[i - 1] + &fib[i - 2]);
    }
    let mut a: Vec<Vec<F>> = (0..n)
        .map(|i| {
            (0..=n)
                .map(|j| {
                    if j == n {
                        number((i + 1 == n) as usize, p)
                    } else {
                        number(1, p) / from_nat(&fib[i + j + 1], p) + number((i == j) as usize, p)
                    }
                })
                .collect()
        })
        .collect();
    for k in 0..n - 1 {
        let (head, rows) = a.split_at_mut(k + 1);
        let pivot = &head[k];
        for row in rows {
            let factor = &row[k] / &pivot[k];
            for j in k + 1..=n {
                row[j] -= &factor * &pivot[j];
            }
        }
    }
    (&a[n - 2][n] - &a[n - 2][n - 1] * (&a[n - 1][n] / &a[n - 1][n - 1])) / &a[n - 2][n - 2]
}
// Return the digits and whether they are settled at this precision.
fn solve(id: u8, n: usize, p: usize, printed: bool) -> (String, bool) {
    let f = |x| number(x, p);
    let pi = || F::pi(p);
    let e = || F::e(p);
    let x = match id {
        1 => f(1).cos().tan().sin(),
        2 => (e() / pi()).sqrt(),
        3 => power(e() + f(1), 3, p).sin(),
        4 => (pi() * f(2011).sqrt()).exp(),
        5 => (f(1) >> 1isize).exp().exp().exp(),
        6 => {
            let mut x = (f(1) / pi()).atanh();
            for _ in 0..3 {
                x = (f(1) - x).atanh();
            }
            x
        }
        7 => power(pi(), 1000, p),
        8 => {
            // Reduce the exact integer modulo 2*pi before rounding the argument.
            let wide = p + 120640 + 32;
            let angle = from_nat(&N::from(6u8).pow(46656), wide);
            let tau = F::pi(wide) << 1isize;
            let turns = (&angle / &tau).trunc();
            (angle - turns * tau).with_precision(p).value().sin()
        }
        9 => (f(10) * (pi() * f(2011).sqrt() / f(3)).tanh().atan()).sin(),
        10 => return ("0".repeat(n as usize), true),
        11 => f(2).sqrt().tan() + f(1).sin().atanh(),
        12 => (-f(2)).exp().asin() + f(2).exp().asinh(),
        13 => {
            let mut x = f(1) >> 1isize;
            for _ in 0..n {
                x = &x * (f(1) - &x) * f(3999) / f(1000);
            }
            x
        }
        14 => {
            // Truncate d = 6 - a_k = (5^k + 3*3^k) / (6^k + 5^k + 3^k), which is in (0, 1).
            // 10^n*d is not an integer, so the digits of 6 - d are the nines' complement.
            let k = if printed { n } else { 100 * n } + 2;
            let (a, b, c) = (power(f(3), k, p), power(f(5), k, p), power(f(6), k, p));
            let d = (&b + f(3) * &a) / (a + b + c);
            if d < f(1) >> (4 * n) as isize {
                return ("9".repeat(n as usize), true); // 0 < d < 10^-n
            }
            let (digits, settled) = settle(fraction(d, n + GUARD));
            let digits = digits.bytes().map(|c| (b'0' + b'9' - c) as char);
            return (digits.collect(), settled);
        }
        15 => harmonic_range(10 * n, p),
        16 => {
            let mut j = f(1);
            for k in (1..=n).rev() {
                j = (j * power(f(k) / f(2 * k + 1), 3, p) + f(21 * k - 8)) >> 3isize;
            }
            let val = pi() * pi() / f(6) - j;
            return settle(significant(val, n as usize + GUARD, p));
        }
        17 => {
            let a = pi() * pi() / f(6);
            let b = zeta(3, p);
            f(4) * &a * &b - f(4) * a - f(2) * b + f(2) * zeta(5, p)
        }
        18 => catalan(p),
        19 => {
            let mut sum = f(0);
            let mut k = 1usize;
            while k.pow(3) < p {
                sum += f(1) / power(f(7), k.pow(3) + 1, p);
                k += 1;
            }
            sum
        }
        20 => {
            let mut x = (pi() * f(2) / f(17)).sin();
            // An error in x grows with the square of the convergent's denominator q.
            // Continue two quotients past the answer: a misread quotient makes one of
            // the next two enormous, which fails the check.
            let mut answer = String::new();
            let (mut ratio, mut growth) = (f64::INFINITY, 0.0);
            for k in 1..=n + 2 {
                if x == F::ZERO {
                    return (answer, false);
                }
                x = f(1) / x;
                let a = floor(&x);
                ratio = a.to_f64().value() + 1.0 / ratio;
                growth += 2.0 * ratio.log2();
                if growth + 48.0 > p as f64 {
                    return (answer, false);
                }
                if k == n {
                    answer = a.to_string();
                }
                x -= from_nat(&a, p);
            }
            return (answer, true);
        }
        21 => {
            let mut x = f(1);
            for _ in 0..p.ilog2() + 4 {
                let y = x.cos().exp();
                x -= (&x - &y) / (f(1) + y * x.sin());
            }
            x
        }
        22 => integral(p),
        23 => return settle(significant(fibonomial(n as usize, p), 10 + GUARD, p)),
        24 => return settle(significant(matrix(n as usize, p), 10 + GUARD, p)),
        _ => unreachable!(),
    };
    settle(fraction(x, n + GUARD))
}
fn answer(id: u8, n: usize, printed: bool) -> String {
    // Each decimal digit takes log2(10) < 3.322 bits. The rest covers the guard
    // digits, rounding errors, and integer parts or cancellation in some problems.
    let mut p = match id {
        20 => (n * 345).div_ceil(100) + 100,
        23 | 24 => 100, // ten digits, and C24 is well conditioned at any dimension
        _ => {
            (n * 3322).div_ceil(1000)
                + 64
                + match id {
                    4 => 220,
                    7 => 1700,
                    9 => 320,
                    13 => 2 * n,
                    16 => 6 * n,
                    _ => 0,
                }
        }
    };
    let mut previous = None;
    loop {
        let (digits, settled) = solve(id, n, p, printed);
        // Agreement settles an answer that really does continue in 0s or 9s,
        // such as the exact integers in small C23 cases.
        if settled || (!digits.is_empty() && previous.as_ref() == Some(&digits)) {
            return digits;
        }
        previous = Some(digits);
        p += p / 4 + 32;
    }
}
pub fn run(mut args: Vec<String>) {
    let mut count = 1;
    if args.len() > 3 && args[args.len() - 2] == "--iterations" {
        count = args.pop().unwrap().parse::<u32>().unwrap_or(0);
        args.pop();
    }
    let id = args
        .first()
        .and_then(|s| s.trim_start_matches(['c', 'C']).parse::<u8>().ok())
        .unwrap_or(0);
    let n = args
        .get(1)
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or(0);
    let printed = id == 14 && args.get(2).is_some_and(|s| s == "--printed");
    if !(1..=24).contains(&id)
        || !(1..=10_000_000).contains(&n)
        || !(1..=10_000_000).contains(&count)
        || args.len() != 2 + usize::from(printed)
        || (id == 23 && n < 4)
        || (id == 24 && n < 2)
    {
        eprintln!("Usage: many-digits C01..C24 SIZE [--printed for C14] [--iterations COUNT]");
        std::process::exit(2);
    }
    for _ in 1..count {
        std::hint::black_box(answer(id, n, printed));
    }
    println!("{}", answer(id, n, printed));
}

fn main() {
    run(std::env::args().skip(1).collect());
}
