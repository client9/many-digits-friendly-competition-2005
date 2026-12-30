#include "many.h"
#define LOG2_39P99 5.3215674 /* upper approximation to log(39.99)/log(2) */
int
main (int argc, char *argv[])
{
  unsigned long N = size_arg (argc, argv), M;
  mpfr_prec_t p;
  mpfr_t i, j;
  char *lo;
  mpfr_exp_t exp_lo;
  int k;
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
      mpfr_set_prec (j, 32);
      mpfr_set_d (i, LOG2_39P99, MPFR_RNDU);
      mpfr_mul_ui (i, i, M, MPFR_RNDU);
      mpfr_add_ui (i, i, 3, MPFR_RNDU);
      p = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_prec (j, p);
      mpfr_set_d (i, 0.5, MPFR_RNDN);
      for (k = 0; k < (int)N; k++)
        {
          mpfr_ui_sub (j, 1, i, MPFR_RNDN);
          mpfr_mul (i, i, j, MPFR_RNDN);
          mpfr_mul_ui (i, i, 3999, MPFR_RNDN);
          mpfr_div_ui (i, i, 1000, MPFR_RNDN);
        }
      st0 = cputime ();
      lo = mpfr_get_str (NULL, &exp_lo, 10, M, i, MPFR_RNDN);
      if (exp_lo < 0)
        {
          size_t zeros = (size_t)-exp_lo;
          memmove (lo + zeros, lo, M - zeros);
          memset (lo, '0', zeros);
        }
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
  mpfr_clear (j);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
