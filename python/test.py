"""Check the mpmath solver on both backends. Run with python/.venv/bin/python python/test.py."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

from mpmath import libmp

SOLVER = Path(__file__).resolve().parent / "solver.py"
ENVIRONMENTS = [{**os.environ, "MPMATH_NOGMPY": "1"}]
if libmp.BACKEND == "gmpy":
    ENVIRONMENTS.append(dict(os.environ))
# Table 1, page 13. The command-line size for N=1 is 10.
TABLE1 = """
5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014
""".split()


def execute(args, env):
    return subprocess.run([sys.executable, SOLVER, *map(str, args)], env=env,
                          capture_output=True, text=True, timeout=60)


cases = [((f"c{i:02}", 10), answer) for i, answer in enumerate(TABLE1, 1)]
cases += [(("C14", 10, "--printed"), "8985176232"), (("c13", 2), "00"),
          (("c23", 4), "3600000000"), (("c23", 5), "3931200000"), (("c24", 2), "5000000000")]
# Repeats reuse cached constants and must not change the answer.
cases += [((f"c{i:02}", 10, "--iterations", 3), answer) for i, answer in enumerate(TABLE1, 1)]
cases += [(("c14", 10, "--printed", "--iterations", 2), "8985176232")]
# Longer answers must have the right length, extend Table 1, and match across backends.
cases += [((f"c{i:02}", 100), None) for i in range(1, 25)]


def check(case):
    args, expected = case
    for env in ENVIRONMENTS:
        result = execute(args, env)
        assert result.returncode == 0, (args, result.stderr)
        answer = result.stdout.removesuffix("\n")
        assert answer.isdigit(), (args, answer)
        problem = int(args[0][1:])
        if problem != 20:
            assert len(answer) == (10 if problem >= 23 else args[1]), (args, answer)
        if args[1] == 100 and (problem <= 12 or problem in (17, 18, 19, 21, 22)):
            assert answer.startswith(TABLE1[problem - 1]), (args, answer)
        expected = expected or answer
        assert answer == expected, (args, answer, expected)


def reject(args):
    result = execute(args, ENVIRONMENTS[0])
    assert result.returncode == 2 and not result.stdout, (args, result)


with ThreadPoolExecutor(4) as pool:
    list(pool.map(check, cases))
    list(pool.map(reject, [[], ["c01"], ["c01", ""], ["c01", "0"], ["c01", "-1"], ["c01", "+10"],
                           ["c01", " 10"], ["c01", "10x"], ["c01", "10000001"], ["c25", "10"],
                           ["", "10"], ["c23", "3"], ["c24", "1"], ["c01", "10", "--printed"],
                           ["c01", "10", "--iterations"], ["c01", "10", "--iterations", "0"],
                           ["c01", "10", "--iterations", "2x"], ["c01", "--iterations", "2"]]))
print(f"{len(cases)} cases passed on {len(ENVIRONMENTS)} mpmath backend(s), plus argument checks.")
