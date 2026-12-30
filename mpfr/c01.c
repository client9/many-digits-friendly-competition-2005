/* solution to problem C01 from the "many digits friendly competition":
   compute the first 10^N decimal digits after the decimal point of
   sin(tan(cos(1))). */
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
      mpfr_set_prec (j, 32);
      mpfr_set_d (j, LOG2_10, MPFR_RNDU);
      mpfr_mul_ui (j, j, M, MPFR_RNDU);
      mpfr_add_ui (j, j, 2, MPFR_RNDU);
      p = mpfr_get_ui (j, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_prec (j, 2);
      mpfr_set_ui (j, 1, MPFR_RNDN);
      mpfr_cos (i, j, MPFR_RNDN);
      mpfr_tan (i, i, MPFR_RNDN);
      mpfr_sin (i, i, MPFR_RNDN);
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
  mpfr_clear (j);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
