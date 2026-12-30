/* solution to problem C19 from the "many digits friendly competition":
   compute the first 10^N decimal digits after the decimal point of
   L = sum((1/7)^(n^3+1), n=1..infinity). */
#include "many.h"
int
main (int argc, char *argv[])
{
  unsigned long N = size_arg (argc, argv), M;
  mpfr_prec_t p, q, j;
  mpfr_t i;
  char *lo;
  mpfr_exp_t exp_lo;
  int st, st0;
  fprintf (stderr, "Using GMP %s and MPFR %s\n", gmp_version,
           mpfr_get_version ());
  st = cputime ();
  mpfr_init (i);
  M = N;
  do
    {
      M += 10;
      mpfr_set_prec (i, 32);
      /* first compute q = ceil(1 + M*log(10)/log(7)) */
      mpfr_set_d (i, LOG7_10, MPFR_RNDU);
      mpfr_mul_ui (i, i, M, MPFR_RNDU);
      mpfr_add_ui (i, i, 1, MPFR_RNDU);
      q = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Truncating L to %lu digits\n", q);
      lo = (char *)malloc (q + 3);
      memset (lo, '0', q + 2);
      lo[1] = '.';
      lo[q + 2] = '\0';
      for (j = 1; j * j * j < q; j++)
        lo[j * j * j + 2] = '1';
      mpfr_set_d (i, LOG2_10, MPFR_RNDU);
      mpfr_mul_ui (i, i, M, MPFR_RNDU);
      mpfr_add_ui (i, i, 1, MPFR_RNDU);
      p = mpfr_get_ui (i, MPFR_RNDU);
      fprintf (stderr, "Setting precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_str (i, lo, 7, MPFR_RNDN);
      free (lo);
      st0 = cputime ();
      lo = mpfr_get_str (NULL, &exp_lo, 10, M, i, MPFR_RNDN);
      st0 = cputime () - st0;
      if (can_round (lo, N - 1, M))
        break;
      mpfr_free_str (lo);
    }
  while (1);
  lo[N - 1] = '\0';
  printf ("0%s\n", lo);
  mpfr_free_str (lo);
  mpfr_clear (i);
  fprintf (stderr, "Cputime: %dms (output %dms)\n", cputime () - st, st0);
  return 0;
}
