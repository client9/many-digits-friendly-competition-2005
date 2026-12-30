/* solution to problem C16 from the "many digits friendly competition" */
#include "many.h"
int
main (int argc, char *argv[])
{
  unsigned long N = size_arg (argc, argv), M;
  mpfr_prec_t p;
  mpfr_t i, j;
  char *lo;
  mpfr_exp_t exp_lo;
  int k;
  int st;
  fprintf (stderr, "Using GMP %s and MPFR %s\n", gmp_version,
           mpfr_get_version ());
  st = cputime ();
  mpfr_init (i);
  mpfr_init (j);
  M = N;
  do
    {
      M += 10;
      p = (mpfr_prec_t)(9.33 * (double)M + 10.0); /* 9.33 ~ log(640)/log(2) */
      fprintf (stderr, "Setting initial precision to %ld\n", p);
      mpfr_set_prec (i, p);
      mpfr_set_prec (j, p);
      mpfr_set_ui (j, 1, MPFR_RNDN);
      for (k = N; k >= 1; k--)
        {
          if (k <= 1625)
            mpfr_mul_ui (j, j, k * k * k, MPFR_RNDN);
          else if (k <= 65535)
            {
              mpfr_mul_ui (j, j, k * k, MPFR_RNDN);
              mpfr_mul_ui (j, j, k, MPFR_RNDN);
            }
          else
            {
              mpfr_mul_ui (j, j, k, MPFR_RNDN);
              mpfr_mul_ui (j, j, k, MPFR_RNDN);
              mpfr_mul_ui (j, j, k, MPFR_RNDN);
            }
          if (k <= 812)
            mpfr_div_ui (j, j, (2 * k + 1) * (2 * k + 1) * (2 * k + 1),
                         MPFR_RNDN);
          else if (k <= 32767)
            {
              mpfr_div_ui (j, j, (2 * k + 1) * (2 * k + 1), MPFR_RNDN);
              mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
            }
          else
            {
              mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
              mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
              mpfr_div_ui (j, j, 2 * k + 1, MPFR_RNDN);
            }
          mpfr_add_ui (j, j, 21 * k - 8, MPFR_RNDN);
          mpfr_div_2exp (j, j, 3, MPFR_RNDN);
        }
      mpfr_const_pi (i, MPFR_RNDN);
      mpfr_mul (i, i, i, MPFR_RNDN);
      mpfr_div_ui (i, i, 6, MPFR_RNDN);
      mpfr_sub (i, i, j, MPFR_RNDN);
      lo = mpfr_get_str (NULL, &exp_lo, 10, M, i, MPFR_RNDZ);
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
  fprintf (stderr, "Cputime: %dms\n", cputime () - st);
  return 0;
}
