#include "many.h"
static void
compval (mpfr_t x, mpfr_prec_t p)
{
  mpfr_t y, i;
  mpfr_set_prec (x, p);
  mpfr_init2 (y, p);
  mpfr_init2 (i, 2);
  mpfr_set_si (i, -2, MPFR_RNDN);
  mpfr_exp (y, i, MPFR_RNDN);       /* err < 1/8 * 2^(-p) */
  mpfr_sqr (x, y, MPFR_RNDN);       /* err < 1/20 * 2^(-p) */
  mpfr_add_ui (x, x, 1, MPFR_RNDN); /* err < 21/20 * 2^(-p) */
  mpfr_sqrt (x, x, MPFR_RNDN);      /* err < 61/40 * 2^(-p) */
  mpfr_log1p (x, x, MPFR_RNDN);     /* err < (61/80 + 1/2) * 2^(-p) */
  mpfr_asin (y, y, MPFR_RNDN);      /* err < 1/4 * 2^(-p) */
  mpfr_add (x, x, y, MPFR_RNDN);    /* err < 121/80 * 2^(-p) -> 2 guard bits */
  mpfr_clear (y);
  mpfr_clear (i);
}
int
main (int argc, char *argv[])
{
  unsigned long N = size_arg (argc, argv), M;
  mpfr_prec_t p;
  mpfr_t i, j;
  char *lo;
  mpfr_exp_t exp_lo;
  int st, st0;
  fprintf (stderr, "Using GMP %s and MPFR %s\n", gmp_version,
           mpfr_get_version ());
  st = cputime ();
  mpfr_init (i);
  mpfr_init (j);
  M = N;
  do
    {
      M += 10;
      mpfr_set_prec (i, 32);
      mpfr_set_d (i, LOG2_10, MPFR_RNDU);
      mpfr_mul_ui (i, i, M, MPFR_RNDU);
      mpfr_add_ui (i, i, 2, MPFR_RNDU);
      p = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      compval (i, p);
      st0 = cputime ();
      lo = mpfr_get_str (NULL, &exp_lo, 10, M, i, MPFR_RNDN);
      st0 = cputime () - st0;
      if (can_round (lo, N, M))
        break;
      mpfr_free_str (lo);
    }
  while (1);
  lo[N] = '\0';
  printf ("%s\n", lo);
  mpfr_free_str (lo);
  mpfr_clear (i);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
