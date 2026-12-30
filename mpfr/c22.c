#include "many.h"

/* Replace the unavailable crq.h quadrature with Taylor integration.
   Store only odd powers of u. For y=sin(u), z=cos(u), use
   y'=u'z and z'=-u'y. The input array becomes u' during composition. */
static mpfr_t *
series (size_t count, mpfr_prec_t p)
{
  mpfr_t *a = calloc (count, sizeof *a);
  if (!a)
    {
      perror ("calloc");
      exit (1);
    }
  for (size_t i = 0; i < count; ++i)
    mpfr_init2 (a[i], p);
  return a;
}

static void
release (mpfr_t *a, size_t count)
{
  for (size_t i = 0; i < count; ++i)
    mpfr_clear (a[i]);
  free (a);
}

#define R MPFR_RNDN
static mpfr_t *
compose (mpfr_t *u, size_t count, mpfr_prec_t p)
{
  mpfr_t *y = series (count, p), *z = series (count, p);
  mpfr_set_ui (z[0], 1, R);
  for (size_t i = 0; i < count; ++i)
    {
      mpfr_mul_ui (u[i], u[i], 2 * i + 1, R);
      if (i)
        {
          mpfr_set_zero (z[i], 1);
          for (size_t j = 0; j < i; ++j)
            mpfr_fma (z[i], u[j], y[i - 1 - j], z[i], R);
          mpfr_div_si (z[i], z[i], -2 * (long)i, R);
        }
      mpfr_set_zero (y[i], 1);
      for (size_t j = 0; j <= i; ++j)
        mpfr_fma (y[i], u[j], z[i - j], y[i], R);
      mpfr_div_ui (y[i], y[i], 2 * i + 1, R);
    }
  release (u, count);
  release (z, count);
  return y;
}

static int
solve (int argc, char **argv)
{
  unsigned long n = size_arg (argc, argv);
  for (unsigned long m = n + 16;; m += 16)
    {
      mpfr_prec_t p = (mpfr_prec_t)(m * LOG2_10) + 32;
      /* On |x|=2 the modulus is <= sinh(sinh(sinh(2))) < 2^28.
         Cauchy's estimate bounds the tail by 2^(28-2*count). */
      size_t count = p / 2 + 20;
      mpfr_t *a = series (count, p);
      mpfr_set_ui (a[0], 1, R);
      for (size_t i = 1; i < count; ++i)
        {
          mpfr_div_ui (a[i], a[i - 1], 2 * i, R);
          mpfr_div_si (a[i], a[i], -2 * (long)i - 1, R);
        }
      a = compose (a, count, p);
      a = compose (a, count, p);
      mpfr_t sum;
      mpfr_init2 (sum, p);
      mpfr_set_zero (sum, 1);
      for (size_t i = count; i--;)
        {
          mpfr_div_ui (a[i], a[i], 2 * i + 2, R);
          mpfr_add (sum, sum, a[i], R);
        }
      mpfr_exp_t e;
      char *digits = mpfr_get_str (NULL, &e, 10, m, sum, R);
      release (a, count);
      mpfr_clear (sum);
      int ok = can_round (digits, n, m);
      if (ok)
        {
          digits[n] = 0;
          fprintf (out, "%s\n", digits);
        }
      mpfr_free_str (digits);
      if (ok)
        return 0;
    }
}
