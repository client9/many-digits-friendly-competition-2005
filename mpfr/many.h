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
static inline void
usage (const char *program)
{
  fprintf (stderr,
           "Usage: %s SIZE [--iterations COUNT] (each 1..10000000)\n",
           program);
  exit (2);
}
/* Returns 0 unless s is a whole number in 1..10000000. */
static inline unsigned long
whole_number (const char *s)
{
  if (!*s || strspn (s, "0123456789") != strlen (s))
    return 0;
  unsigned long x = strtoul (s, NULL, 10);
  return x <= 10000000 ? x : 0;
}
static inline unsigned long
size_arg (int argc, char **argv)
{
  unsigned long n = argc == 2 ? whole_number (argv[1]) : 0;
  if (!n)
    usage (argv[0]);
  return n;
}
/* Each program defines solve, which computes the answer and writes it to out.
   Earlier iterations do the same work, including formatting, but write to
   /dev/null and skip the progress notes. MPFR keeps its cached constants. */
static FILE *out;
#define note(...)                                                             \
  do                                                                          \
    {                                                                         \
      if (out == stdout)                                                      \
        fprintf (stderr, __VA_ARGS__);                                        \
    }                                                                         \
  while (0)
static int solve (int argc, char **argv);
int
main (int argc, char **argv)
{
  unsigned long count = 1;
  if (argc > 2 && !strcmp (argv[argc - 2], "--iterations"))
    {
      count = whole_number (argv[argc - 1]);
      if (!count)
        usage (argv[0]);
      argc -= 2;
    }
  if (count > 1)
    {
      out = fopen ("/dev/null", "w");
      if (!out)
        {
          perror ("/dev/null");
          return 1;
        }
      while (--count)
        {
          int status = solve (argc, argv);
          if (status)
            return status;
        }
      fclose (out);
    }
  out = stdout;
  return solve (argc, argv);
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
