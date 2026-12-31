#!/usr/bin/env python3
"""CASL expressions and assignments.

Usage: python3 run.py /path/to/CAVIAR
"""
import os, subprocess, sys, tempfile

# (setup lines, condition that must be true)
CASES = [
    ("real a 2+3*4", "a == 14"), ("real a (2+3)*4", "a == 20"), ("real a 4*(2+3)", "a == 20"),
    ("real a ((1+2)*(3+4))/7", "a == 3"), ("real a -2\nreal b 3*-a", "b == 6"), ("real a 2^3", "a == 8"),
    ("real a -2^2", "a == -4"), ("real a 2^3^2", "a == 512"), ("real a 2*3^2", "a == 18"),
    ("real a 2^-1", "a == 0.5"), ("real a sqrt(16)+1", "a == 5"), ("real a 2*cos(0)^2", "a == 2"),
    ("real a abs(1-5)", "a == 4"), ("real a floor(pi)", "a == 3"), ("real a 7 % 4", "a == 3"),
    ("int i 7//2", "i == 3"), ("real a 1.5e-3", "a == 0.0015"), ("real a 2 + 3", "a == 5"),
    ("real a 5# comment", "a == 5"), ("int i 1\ni = i+1", "i == 2"), ("int i 1\ni += 4", "i == 5"),
    ("int i 9\ni -= 4", "i == 5"), ("int i 3\ni *= 4", "i == 12"), ("real a 9\na /= 2", "a == 4.5"),
    ("int i 1\ni ++", "i == 2"), ("int i 1\ni--", "i == 0"), ("int i 0\ndo i < 3\ni++\nenddo", "i == 3"),
    ("int i 0\ndo i < 3 # comment\ni += 1\nenddo # done", "i == 3"),
]


def main(binary):
    failed = 0
    for setup, condition in CASES:
        with tempfile.TemporaryDirectory() as d:
            open(os.path.join(d, "in.casl"), "w").write(f'{setup}\nif {condition}\nprint "yes"\nendif\nexit\n')
            try:
                out = subprocess.run([os.path.abspath(binary), "-i", "in.casl"], cwd=d, capture_output=True,
                                     text=True, timeout=10).stdout
            except subprocess.TimeoutExpired:
                out = "timeout"
        ok = "yes" in out.split("\n")
        failed += not ok
        print(f"{setup!r:42s} {condition:12s} {'PASS' if ok else 'FAIL'}")
    print(f"{len(CASES) - failed} of {len(CASES)} passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main(sys.argv[1])
