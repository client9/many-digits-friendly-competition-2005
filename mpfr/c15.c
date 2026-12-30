/* solution to problem C15 from the "many digits friendly competition":
   compute the first 10^N decimal digits after the decimal point of
   h(10^(N+1)) where
   h(n) = sum(1/k, k=n..n^2).
     According to (6.3.2) in Abramowitz & Stegun, we have:
     Psi(n) = -gamma + sum(1/k, k=1..n-1)
     thus h(n) = Psi(n^2+1) - Psi(n) and we are reduced to the problem of
     computing n/10 digits of Psi(n^2+1) - Psi(n).
     Formula (6.3.18) from Abramowitz & Stegun gives:
     Psi(z) ~ log(z) - 1/(2z) - sum(B[2k]/(2kz^(2k)), k=1..infinity).
     Since we have |B[2k]| <= 2*(2k)!/(2Pi)^(2k)/(1-2^(1-2k)) (23.1.15),
     we deduce |B[2k]/(2kz^(2k))| <= 2/k (2k)!/(2Piz)^(2k) for k >= 1
     Using n! <= (n/e)^n*sqrt(8*n) which is true for n >= 1, we get
     |B[2k]/(2kz^(2k))| <= 8 * (k/(ePiz))^(2k).
     The minimum is of (k/(ePiz))^(2k) is obtained for k ~ Piz,
     with a value of e^(-2k) ~ e^(-2Piz). Thus to get a sufficient
     accuracy, we need that z is large enough.
     Here we have:
     (a) for Psi(n): z=n and we want n/10 digits, i.e. an error of 10^(-n/10).
         We have e^(-2Piz) ~ 2^(-9.06n) and 10^(-n/10) ~ 2^(-0.33n), thus ok.
     (b) for Psi(n^2+1): z=n^2+1 and we still want n/10 digits. This is ok too.
     Let R(z) = sum(B[2k]/(2kz^(2k)), k=1..infinity).
     We have Psi(n^2+1) - Psi(n) ~ log((n^2+1)/n) - 1/(2(n^2+1)) + 1/(2n)
                                   + R(n) - R(n^2+1).
*/
#include "many.h"
#define USE_H
#ifdef USE_H
/* return 1/(a+1) + ... + 1/b into p/q */
void
h (mpz_t P, mpz_t Q, unsigned long a, unsigned long b, mpfr_prec_t p,
   mp_rnd_t rnd)
{
  if (a + 1 == b)
    {
      mpz_set_ui (P, 1);
      mpz_set_ui (Q, b);
    }
  else
    {
      unsigned long c = (a + b) / 2;
      mpz_t P2, Q2;
      size_t lq, lp, l;
      h (P, Q, a, c, p, rnd);
      mpz_init (P2);
      mpz_init (Q2);
      h (P2, Q2, c, b, p, rnd);
      /* P/Q + P2/Q2 = (P*Q2+Q*P2)/(Q*Q2) */
      mpz_mul (P, P, Q2);
      mpz_mul (P2, P2, Q);
      mpz_add (P, P, P2);
      mpz_mul (Q, Q, Q2);
      if ((lq = mpz_sizeinbase (Q, 2)) > (size_t)p
          && (lp = mpz_sizeinbase (P, 2)) > (size_t)p)
        {
          l = (lq > lp) ? lp : lq;
          l = l - p;
          if (rnd == MPFR_RNDD)
            {
              mpz_tdiv_q_2exp (P, P, l);
              mpz_cdiv_q_2exp (Q, Q, l);
            }
          else /* MPFR_RNDU */
            {
              mpz_cdiv_q_2exp (P, P, l);
              mpz_tdiv_q_2exp (Q, Q, l);
            }
        }
      mpz_clear (P2);
      mpz_clear (Q2);
    }
}
#endif
/* [Copied from mpfr/lngamma.c.]
   assuming b[0]...b[2(n-1)] are computed, computes and stores B[2n]*(2n+1)!
  t/(exp(t)-1) = sum(B[j]*t^j/j!, j=0..infinity)
  thus t = (exp(t)-1) * sum(B[j]*t^j/j!, n=0..infinity).
  Taking the coefficient of degree n+1 > 1, we get:
  0 = sum(1/(n+1-k)!*B[k]/k!, k=0..n)
  which gives:
  B[n] = -sum(binomial(n+1,k)*B[k], k=0..n-1)/(n+1).
  Let C[n] = B[n]*(n+1)!.
  Then C[n] = -sum(binomial(n+1,k)*C[k]*n!/(k+1)!,   k=0..n-1),
  which proves that the C[n] are integers.
*/
static mpz_t *
bernoulli (mpz_t *b, unsigned long n)
{
  if (n == 0)
    {
      b = (mpz_t *)malloc (sizeof (mpz_t));
      mpz_init_set_ui (b[0], 1);
    }
  else
    {
      mpz_t t;
      unsigned long k;
      b = (mpz_t *)realloc (b, (n + 1) * sizeof (mpz_t));
      mpz_init (b[n]);
      /* b[n] = -sum(binomial(2n+1,2k)*C[k]*(2n)!/(2k+1)!, k=0..n-1) */
      mpz_init_set_ui (t, 2 * n + 1);
      mpz_mul_ui (t, t, 2 * n - 1);
      mpz_mul_ui (t, t, 2 * n);
      mpz_mul_ui (t, t, n);
      mpz_div_ui (t, t, 3); /* exact: t=binomial(2*n+1,2*k)*(2*n)!/(2*k+1)!
                               for k=n-1 */
      mpz_mul (b[n], t, b[n - 1]);
      for (k = n - 1; k-- > 0;)
        {
          if (k < 128)
            mpz_mul_ui (t, t,
                        (2 * k + 1) * (2 * k + 2) * (2 * k + 2) * (2 * k + 3));
          else if (k < 32767)
            {
              mpz_mul_ui (t, t, (2 * k + 1) * (2 * k + 3));
              mpz_mul_ui (t, t, (2 * k + 2) * (2 * k + 2));
            }
          else
            {
              mpz_mul_ui (t, t, 2 * k + 1);
              mpz_mul_ui (t, t, 2 * k + 2);
              mpz_mul_ui (t, t, 2 * k + 2);
              mpz_mul_ui (t, t, 2 * k + 3);
            }
          if (n - k < 32768)
            mpz_div_ui (t, t, (2 * (n - k) + 1) * 2 * (n - k));
          else
            {
              mpz_div_ui (t, t, 2 * (n - k) + 1);
              mpz_div_ui (t, t, 2 * (n - k));
            }
          mpz_addmul (b[n], t, b[k]);
        }
      /* take into account C[1] */
      mpz_mul_ui (t, t, 2 * n + 1);
      mpz_div_2exp (t, t, 1);
      mpz_sub (b[n], b[n], t);
      mpz_neg (b[n], b[n]);
      mpz_clear (t);
    }
  return b;
}
int
main (int argc, char *argv[])
{
  unsigned long N = size_arg (argc, argv), M, k, n;
  mpfr_prec_t p;
  mpfr_t i, j, t, s;
  char *lo;
  int st, st0, stb = 0;
  mpfr_exp_t e;
  mpz_t *B, tmp;
  unsigned long Bm = 0; /* number of allocated B[] */
  int overflow;
  mpz_t P, Q;
  fprintf (stderr, "Using GMP %s and MPFR %s\n", gmp_version,
           mpfr_get_version ());
  st = cputime ();
  mpfr_init (i);
  mpfr_init (j);
  mpfr_init (t);
  mpfr_init (s);
  mpz_init (tmp);
  mpz_init (P);
  mpz_init (Q);
  n = 10 * N;
  /* h(10*N) is about log(10*N).
     For N<=10^7, this is less than 8 digits. */
  M = N + 8;
  do
    {
      M += 10;
      mpfr_set_prec (i, 32);
      mpfr_set_d (i, LOG2_10, MPFR_RNDU);
      mpfr_mul_ui (i, i, M, MPFR_RNDU);
      mpfr_add_ui (i, i, 6, MPFR_RNDU);
      p = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_prec (j, p);
      mpfr_set_prec (t, p);
      mpfr_set_prec (s, p);
      if (Bm == 0)
        {
          B = bernoulli ((mpz_t *)0, 0);
          B = bernoulli (B, 1);
          Bm = 2;
        }
      /* first compute R(n) in s */
      st0 = cputime ();
#ifndef USE_H
      mpfr_set_ui (s, 0, MPFR_RNDN); /* sum */
      mpfr_set_ui (j, 1, MPFR_RNDN); /* 1/(2k+1)!/z^(2k) */
      for (k = 1;; k++)
        {
          mpfr_div_ui (j, j, 2 * k, MPFR_RNDN);
          mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
          mpfr_div_ui (j, j, n, MPFR_RNDN);
          mpfr_div_ui (j, j, n, MPFR_RNDN);
          /* compute C[2k] */
          if (Bm <= k)
            {
              stb -= cputime ();
              B = bernoulli (B, k); /* B[2m]*(2m+1)!, exact */
              stb += cputime ();
              Bm++;
            }
          mpfr_mul_z (t, j, B[k], MPFR_RNDN);
          mpfr_div_ui (t, t, 2 * k, MPFR_RNDN);
          mpfr_add (s, s, t, MPFR_RNDN);
          if (mpfr_get_exp (t) + (mpfr_exp_t)p < 0)
            break;
        }
      fprintf (stderr, "Psi(n) needed %lu terms\n", k);
      fprintf (stderr, "last B[2k] has %lu bits\n", mpz_sizeinbase (B[k], 2));
      fprintf (stderr, "bernoulli took %dms\n", stb);
#else
      h (P, Q, 0, 10 * N - 1, p, MPFR_RNDD);
      mpfr_set_z (s, P, MPFR_RNDN);
      mpfr_div_z (s, s, Q, MPFR_RNDN);
      mpfr_neg (s, s, MPFR_RNDN);
#endif
      st0 = cputime () - st0;
      fprintf (stderr, "Psi(n) needed %dms\n", st0);
      /* now compute R(n^2+1) and subtract it to s */
      st0 = cputime ();
      mpfr_set_ui (j, 1, MPFR_RNDN); /* 1/(2k+1)!/z^(2k) */
      overflow = n > (ULONG_MAX - 1) / n;
      if (overflow)
        {
          mpz_set_ui (tmp, n);
          mpz_mul (tmp, tmp, tmp);  /* n^2 */
          mpz_add_ui (tmp, tmp, 1); /* n^2+1 */
          mpz_mul (tmp, tmp, tmp);  /* (n^2+1)^2 */
          mpfr_set_prec (i, mpz_sizeinbase (tmp, 2));
          mpfr_set_z (i, tmp, MPFR_RNDN);
        }
      for (k = 1;; k++)
        {
          mpfr_div_ui (j, j, 2 * k, MPFR_RNDN);
          mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
          if (overflow)
            {
              mpfr_div (j, j, i, MPFR_RNDN);
            }
          else
            {
              mpfr_div_ui (j, j, n * n + 1, MPFR_RNDN);
              mpfr_div_ui (j, j, n * n + 1, MPFR_RNDN);
            }
          /* compute C[2k] */
          if (Bm <= k) /* should not happen here */
            {
              stb -= cputime ();
              B = bernoulli (B, k); /* B[2m]*(2m+1)!, exact */
              stb += cputime ();
              Bm++;
            }
          mpfr_mul_z (t, j, B[k], MPFR_RNDN);
          mpfr_div_ui (t, t, 2 * k, MPFR_RNDN);
          mpfr_sub (s, s, t, MPFR_RNDN);
          if (mpfr_get_exp (t) + (mpfr_exp_t)p < 0)
            break;
        }
      st0 = cputime () - st0;
      fprintf (stderr, "Psi(n^2+1) needed %lu terms and %dms\n", k, st0);
      fprintf (stderr, "bernoulli took %dms\n", stb);
      if (overflow)
        mpfr_set_prec (i, p);
      /* add log((n^2+1)/n), or log(n^2+1) for USE_H */
      mpz_set_ui (tmp, n);
      mpz_mul_ui (tmp, tmp, n);
      mpz_add_ui (tmp, tmp, 1); /* n^2+1 */
      mpfr_set_z (i, tmp, MPFR_RNDN);
#ifndef USE_H
      mpfr_div_ui (i, i, n, MPFR_RNDN);
#endif
      mpfr_log (i, i, MPFR_RNDN);
      mpfr_add (s, s, i, MPFR_RNDN);
      /* add 1/(2n) - 1/(2(n^2+1)) = 1/2 * (n^2 - n + 1)/(n^2 + 1)/n */
      mpfr_set_z (i, tmp, MPFR_RNDN); /* n^2+1 */
#ifdef USE_H
      mpfr_ui_div (i, 1, i, MPFR_RNDN);
      mpfr_neg (i, i, MPFR_RNDN);
#else
      mpfr_sub_ui (i, i, n, MPFR_RNDN); /* n^2 - n + 1 */
      mpfr_div_z (i, i, tmp, MPFR_RNDN);
      mpfr_div_ui (i, i, n, MPFR_RNDN);
#endif
      mpfr_div_2exp (i, i, 1, MPFR_RNDN);
      mpfr_add (s, s, i, MPFR_RNDN);
#ifdef USE_H
      mpfr_const_euler (j, MPFR_RNDN);
      mpfr_add (s, s, j, MPFR_RNDN);
#endif
      st0 = cputime ();
      lo = mpfr_get_str (NULL, &e, 10, M, s, MPFR_RNDN);
      st0 = cputime () - st0;
      if (can_round (lo + e, N, M - e))
        break;
      mpfr_free_str (lo);
    }
  while (1);
  lo += e;
  lo[N] = '\0';
  printf ("%s\n", lo);
  mpfr_free_str (lo - e);
  while (Bm--)
    mpz_clear (B[Bm]);
  free (B);
  mpfr_clear (i);
  mpfr_clear (j);
  mpfr_clear (t);
  mpfr_clear (s);
  mpz_clear (tmp);
  mpz_clear (P);
  mpz_clear (Q);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
