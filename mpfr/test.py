"""Table 1, page 13. The command-line size for N=1 is 10."""
import subprocess

answers = """
5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
0204081880 8 3029640012 4078390263 9433912411 1014362014
""".split()


def run(i, *args):
    result = subprocess.run([f"./c{i:02}", *args], capture_output=True,
                            text=True, check=True, timeout=30)
    return result.stdout.strip()


for i, expected in enumerate(answers, 1):
    actual = run(i, "10")
    assert actual == expected, (i, actual, expected)
    longer = run(i, "100")
    assert run(i, "100", "--iterations", "3") == longer, i
    if i <= 12 or i in (17, 18, 19, 21, 22):
        assert longer.startswith(expected), (i, longer)
    assert longer.isdigit(), (i, longer)
    if i != 20:
        assert len(longer) == (10 if i >= 23 else 100), (i, longer)
assert run(14, "10", "--printed") == "8985176232"
assert run(14, "10", "--printed", "--iterations", "2") == "8985176232"
assert run(13, "2") == "00"
assert run(23, "4") == "3600000000"
assert run(23, "5") == "3931200000"
for args in ([], ["0"], ["-1"], ["10x"], ["10", "--iterations"], ["10", "--iterations", "0"],
             ["10", "--iterations", "2x"], ["--iterations", "2"]):
    assert subprocess.run(["./c01", *args], capture_output=True).returncode == 2
print("All 24 Table 1 answers and size-100 smoke tests passed.")
