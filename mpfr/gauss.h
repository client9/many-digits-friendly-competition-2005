/* Interval elimination for the positive definite matrix I + X. */
static int
gauss (mpfi_t **a, mpfi_t *b, unsigned long n)
{
  mpfi_t factor, tmp;
  mpfi_init2 (factor, mpfi_get_prec (b[0]));
  mpfi_init2 (tmp, mpfi_get_prec (b[0]));
  int failed = 1;
  for (unsigned long k = 0; k < n; ++k)
    {
      if (mpfi_has_zero (a[k][k]))
        goto done;
      for (unsigned long i = k + 1; i < n; ++i)
        {
          mpfi_div (factor, a[i][k], a[k][k]);
          for (unsigned long j = k + 1; j < n; ++j)
            {
              mpfi_mul (tmp, factor, a[k][j]);
              mpfi_sub (a[i][j], a[i][j], tmp);
            }
          mpfi_mul (tmp, factor, b[k]);
          mpfi_sub (b[i], b[i], tmp);
        }
    }
  /* Only the last two entries are needed. */
  mpfi_div (b[n - 1], b[n - 1], a[n - 1][n - 1]);
  mpfi_mul (tmp, a[n - 2][n - 1], b[n - 1]);
  mpfi_sub (b[n - 2], b[n - 2], tmp);
  mpfi_div (b[n - 2], b[n - 2], a[n - 2][n - 2]);
  failed = 0;
done:
  mpfi_clear (factor);
  mpfi_clear (tmp);
  return failed;
}
