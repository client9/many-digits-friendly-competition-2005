use malachite::base::num::{
    arithmetic::traits::{Abs, Pow},
    conversion::traits::RoundingFrom,
};
use malachite::base::rounding_modes::RoundingMode::Floor;
use malachite::{Float as F, Natural as N, Rational as Q};

fn number(x: u64, p: u64) -> F {
    F::from_unsigned_prec(x, p).0
}
fn dec(n: u64) -> N {
    N::from(10u8).pow(n)
}
fn floor(x: &F) -> N {
    N::rounding_from(x, Floor).0
}
fn pad_digits(value: N, width: u64) -> String {
    let digits = value.to_string();
    "0".repeat(width as usize - digits.len()) + &digits
}
fn fraction(x: F, n: u64) -> String {
    let scale = dec(n);
    let exact = Q::try_from(x.abs()).unwrap() * Q::from(&scale);
    let digits = N::rounding_from(exact, Floor).0 % scale;
    pad_digits(digits, n)
}
// Scale by a decimal power inferred from the exact binary float's ratio.
fn significant(x: F, n: usize) -> String {
    let ratio = Q::try_from(x.abs()).unwrap();
    let (top, bottom) = ratio.into_numerator_and_denominator();
    let shift = n as i64 + bottom.to_string().len() as i64 - top.to_string().len() as i64;
    let integer = if shift >= 0 {
        top * dec(shift as u64) / bottom
    } else {
        top / (bottom * dec((-shift) as u64))
    };
    integer.to_string().chars().take(n).collect()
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
fn power(mut x: F, mut k: u64, p: u64) -> F {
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
fn zeta(s: u64, p: u64) -> F {
    let mut weight = N::from(1u8) << p;
    let mut choose = N::from(1u8);
    let mut sum = number(0, p);
    for k in 0..p {
        weight -= &choose;
        let term = F::from_natural_prec_ref(&weight, p).0 / power(number(k + 1, p), s, p);
        if k % 2 == 0 {
            sum += term;
        } else {
            sum -= term;
        }
        choose = choose * N::from(p - k) / N::from(k + 1);
    }
    (sum >> p) / (number(1, p) - (number(1, p) >> (s - 1)))
}
// Odd coefficients of sin(u). Differentiate sin(u) and cos(u) together.
fn compose(mut u: Vec<F>, p: u64) -> Vec<F> {
    let mut sin = Vec::<F>::new();
    let mut cos = vec![number(1, p)];
    for i in 0..u.len() {
        u[i] *= number((2 * i + 1) as u64, p);
        if i > 0 {
            let mut a = number(0, p);
            for j in 0..i {
                a -= &u[j] * &sin[i - 1 - j];
            }
            cos.push(a / number((2 * i) as u64, p));
        }
        let mut a = number(0, p);
        for j in 0..=i {
            a += &u[j] * &cos[i - j];
        }
        sin.push(a / number((2 * i + 1) as u64, p));
    }
    sin
}
fn integral(p: u64) -> F {
    let mut a = vec![number(1, p)];
    for i in 1..p / 2 + 20 {
        a.push(-a.last().unwrap() / number(2 * i, p) / number(2 * i + 1, p));
    }
    compose(compose(a, p), p)
        .into_iter()
        .enumerate()
        .rev()
        .fold(number(0, p), |s, (i, x)| {
            s + x / number((2 * i + 2) as u64, p)
        })
}
fn fibonacci(count: usize) -> Vec<N> {
    let mut fib = vec![N::from(0u8), N::from(1u8)];
    for i in 2..count {
        fib.push(&fib[i - 1] + &fib[i - 2]);
    }
    fib
}
// The C23 entry is an exact integer.
fn fibonomial(n: usize) -> String {
    let fib = fibonacci(2 * n);
    let product = |range: std::ops::RangeInclusive<usize>| {
        range.map(|i| &fib[i]).fold(N::from(1u8), |a, b| a * b)
    };
    let top = product(n - 1..=2 * n - 6);
    let bottom = if n == 4 {
        N::from(1u8)
    } else {
        product(1..=n - 4)
    };
    let twice = (top / bottom).pow(2) * product(2 * n - 5..=2 * n - 2) * &fib[2 * n - 4];
    // Half of this and five times this have the same digits.
    let digits = (twice * N::from(5u8)).to_string();
    format!("{digits:0<10}")[..10].to_string()
}
fn matrix(n: usize, p: u64) -> F {
    let fib = fibonacci(2 * n);
    let mut a: Vec<Vec<F>> = (0..n)
        .map(|i| {
            (0..=n)
                .map(|j| {
                    if j == n {
                        number((i + 1 == n) as u64, p)
                    } else {
                        number(1, p) / F::from_natural_prec_ref(&fib[i + j + 1], p).0
                            + number((i == j) as u64, p)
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
fn solve(id: u8, n: u64, p: u64, printed: bool) -> (String, bool) {
    let f = |x| number(x, p);
    let pi = || F::pi_prec(p).0;
    let e = || F::e_prec(p).0;
    let x = match id {
        1 => f(1).cos_prec(p).0.tan_prec(p).0.sin_prec(p).0,
        2 => (e() / pi()).sqrt_prec(p).0,
        3 => power(e() + f(1), 3, p).sin_prec(p).0,
        4 => (pi() * f(2011).sqrt_prec(p).0).exp_prec(p).0,
        5 => (f(1) >> 1u32).exp_prec(p).0.exp_prec(p).0.exp_prec(p).0,
        6 => {
            let mut x = (f(1) / pi()).atanh_prec(p).0;
            for _ in 0..3 {
                x = (f(1) - x).atanh_prec(p).0;
            }
            x
        }
        7 => power(pi(), 1000, p),
        8 => {
            F::from_natural_prec(N::from(6u8).pow(46656), 120640)
                .0
                .sin_prec(p)
                .0
        }
        9 => {
            (f(10)
                * (pi() * f(2011).sqrt_prec(p).0 / f(3))
                    .tanh_prec(p)
                    .0
                    .atan_prec(p)
                    .0)
                .sin_prec(p)
                .0
        }
        10 => return ("0".repeat(n as usize), true),
        11 => f(2).sqrt_prec(p).0.tan_prec(p).0 + f(1).sin_prec(p).0.atanh_prec(p).0,
        12 => (-f(2)).exp_prec(p).0.asin_prec(p).0 + f(2).exp_prec(p).0.asinh_prec(p).0,
        13 => {
            let mut x = f(1) >> 1u32;
            for _ in 0..n {
                x = &x * (f(1) - &x) * f(3999) / f(1000);
            }
            x
        }
        14 => {
            let k = if printed { n } else { 100 * n } + 2;
            let a = N::from(3u8).pow(k);
            let b = N::from(5u8).pow(k);
            let c = N::from(6u8).pow(k);
            let den = &a + &b + c;
            let scale = dec(n);
            let deficit = ((&scale * (a * N::from(3u8) + b)) + &den - N::from(1u8)) / den;
            return (pad_digits(scale - deficit, n), true);
        }
        15 => {
            let m = 10 * n;
            // H_(m^2) - H_(m-1) = psi(m^2+1) - psi(m).
            // Approximate each log-gamma derivative with step 2^-p.
            let work = 2 * p + 64;
            let derivative = |k| {
                let x = number(k, work);
                let step = number(1, work) >> p;
                ((&x + step).ln_gamma_prec(work).0 - x.ln_gamma_prec(work).0) << p
            };
            derivative(m * m + 1) - derivative(m)
        }
        16 => {
            let mut j = f(1);
            for k in (1..=n).rev() {
                j = (j * power(f(k) / f(2 * k + 1), 3, p) + f(21 * k - 8)) >> 3u32;
            }
            let val = pi() * pi() / f(6) - j;
            return settle(significant(val, n as usize + GUARD));
        }
        17 => {
            let a = pi() * pi() / f(6);
            let b = zeta(3, p);
            f(4) * &a * &b - f(4) * a - f(2) * b + f(2) * zeta(5, p)
        }
        18 => F::catalans_constant_prec(p).0,
        19 => {
            let mut sum = f(0);
            let mut k = 1u64;
            while k.pow(3) < p {
                sum += f(1) / power(f(7), k.pow(3) + 1, p);
                k += 1;
            }
            sum
        }
        20 => {
            let mut x = (pi() * f(2) / f(17)).sin_prec(p).0;
            // An error in x grows with the square of the convergent's denominator q.
            // Continue two quotients past the answer: a misread quotient makes one of
            // the next two enormous, which fails the check.
            let mut answer = String::new();
            let (mut ratio, mut growth) = (f64::INFINITY, 0.0);
            for k in 1..=n + 2 {
                if x == 0u32 {
                    return (answer, false);
                }
                x = f(1) / x;
                let a = floor(&x);
                ratio = f64::rounding_from(&a, Floor).0 + 1.0 / ratio;
                growth += 2.0 * ratio.log2();
                if growth + 48.0 > p as f64 {
                    return (answer, false);
                }
                if k == n {
                    answer = a.to_string();
                }
                x -= F::from_natural_prec(a, p).0;
            }
            return (answer, true);
        }
        21 => {
            let mut x = f(1);
            for _ in 0..p.ilog2() + 4 {
                let y = x.cos_prec_ref(p).0.exp_prec(p).0;
                x -= (&x - &y) / (f(1) + y * x.sin_prec_ref(p).0);
            }
            x
        }
        22 => integral(p),
        23 => return (fibonomial(n as usize), true),
        24 => return settle(significant(matrix(n as usize, p).abs(), 10 + GUARD)),
        _ => unreachable!(),
    };
    settle(fraction(x, n + GUARD as u64))
}
fn answer(id: u8, n: u64, printed: bool) -> String {
    // Each decimal digit takes log2(10) < 3.322 bits. The rest covers the guard
    // digits, rounding errors, and integer parts or cancellation in some problems.
    let mut p = match id {
        20 => (n * 345).div_ceil(100) + 100,
        24 => 100, // ten digits of a well-conditioned system, at any dimension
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
        // Agreement settles an answer that really does continue in 0s or 9s.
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
    let n = args.get(1).and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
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
