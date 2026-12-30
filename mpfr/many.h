#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <mpfr.h>
#ifdef USE_MPFI
#include <mpfi.h>
#define LEFT(x) (&(x)->left)
#define RIGHT(x) (&(x)->right)
#endif
#define LOG2_10 3.321928094887363
#define LOG7_10 1.183294662455
static inline int
cputime (void)
{
  return (int)(1000.0 * clock () / CLOCKS_PER_SEC);
}
static inline unsigned long
size_arg (int argc, char **argv)
{
  if (argc != 2 || !argv[1][0]
      || strspn (argv[1], "0123456789") != strlen (argv[1])
      || !strtoul (argv[1], NULL, 10)
      || strtoul (argv[1], NULL, 10) > 10000000)
    {
      fprintf (stderr, "Usage: %s SIZE (1..10000000)\n", argv[0]);
      exit (2);
    }
  return strtoul (argv[1], NULL, 10);
}
/* Retry if a carry or borrow in the last two digits could change the prefix. */
static inline int
can_round (const char *s, size_t n, size_t m)
{
  if (strlen (s) < m || m <= n + 2)
    return 0;
  size_t guard = m - n - 2;
  return strspn (s + n, "0") < guard && strspn (s + n, "9") < guard;
}
