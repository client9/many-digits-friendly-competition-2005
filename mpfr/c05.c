#include "many.h"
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
      mpfr_add_ui (i, i, 25, MPFR_RNDU);
      p = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_prec (j, 2);
      mpfr_set_d (j, 0.5, MPFR_RNDN);
      mpfr_exp (i, j, MPFR_RNDN);
      mpfr_exp (i, i, MPFR_RNDN);
      mpfr_exp (i, i, MPFR_RNDN);
      st0 = cputime ();
      lo = mpfr_get_str (NULL, &exp_lo, 10, M + 3, i, MPFR_RNDN);
      st0 = cputime () - st0;
      if (can_round (lo + 3, N, M))
        break;
      mpfr_free_str (lo);
    }
  while (1);
  lo += 3; /* skip 181 */
  lo[N] = '\0';
  printf ("%s\n", lo);
  mpfr_free_str (lo - 3);
  mpfr_clear (i);
  mpfr_clear (j);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
