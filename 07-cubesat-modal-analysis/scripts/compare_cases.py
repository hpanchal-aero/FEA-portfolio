#!/usr/bin/env python3
"""
Compare the modal frequencies of several Project 07 cases (mesh convergence).

    /usr/bin/python3 scripts/compare_cases.py <case1> <case2> [<case3> ...]

Prints, for each mode index, the frequency in every case and the percentage change from the
previous case. Modes are matched by index, so a crossing of two close modes appears as a jump.
Also prints the largest change for modes 1-2 (payload lateral) and modes 3 to N between the last two cases.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from modes_summary import read_freqs  # noqa: E402


def main():
    cases = sys.argv[1:]
    if len(cases) < 2:
        print(__doc__)
        sys.exit(2)
    freqs = [read_freqs(os.path.join(ROOT, "simulation", c, c + ".dat")) for c in cases]
    n = min(len(f) for f in freqs)
    for j, c in enumerate(cases):
        print("case %d: %s" % (j + 1, c))
    head = "mode  " + "  ".join(["f1[Hz]   "] + ["f%d[Hz]    d%d-%d[%%]" % (j + 1, j, j + 1) for j in range(1, len(cases))])
    print(head)
    changes = []
    for k in range(1, n + 1):
        line = "%3d  %10.2f" % (k, freqs[0][k])
        for j in range(1, len(cases)):
            d = (freqs[j][k] - freqs[j - 1][k]) / freqs[j - 1][k] * 100.0
            line += "  %10.2f %+8.3f" % (freqs[j][k], d)
            if j == len(cases) - 1:
                changes.append((k, d))
        print(line)
    lat = [abs(d) for k, d in changes if k <= 2]
    rest = [abs(d) for k, d in changes if k > 2]
    print("last pair: max |change| modes 1-2 = %.3f %%, modes 3-%d = %.3f %%" % (max(lat), n, max(rest)))
    print("last pair: modes changing by more than 1 %%: %s" % [k for k, d in changes if abs(d) > 1.0])


if __name__ == "__main__":
    main()
