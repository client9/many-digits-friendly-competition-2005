#include "many.h"

static int
solve (int argc, char **argv)
{
  int printed = argc == 3 && !strcmp (argv[2], "--printed");
  unsigned long n = size_arg (argc - printed, argv);
  /* a_k = S_(k+1)/S_k with S_k = 6^k + 5^k + 3^k.
     Compute 6 - a_k exactly as (5^k + 3*3^k)/S_k. */
  unsigned long k = (printed ? n : 100 * n) + 2;
  mpz_t a, b, c, scale;
  mpz_inits (a, b, c, scale, NULL);
  mpz_ui_pow_ui (a, 6, k);
  mpz_ui_pow_ui (b, 5, k);
  mpz_ui_pow_ui (c, 3, k);
  mpz_add (a, a, b);
  mpz_add (a, a, c);
  mpz_addmul_ui (b, c, 3);
  mpz_ui_pow_ui (scale, 10, n);
  mpz_mul (b, b, scale);
  mpz_cdiv_q (b, b, a);
  mpz_sub (b, scale, b);
  gmp_fprintf (out, "%0*Zd\n", (int)n, b);
  mpz_clears (a, b, c, scale, NULL);
  return 0;
}
