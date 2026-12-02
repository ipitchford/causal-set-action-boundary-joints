# SPDX-License-Identifier: MIT
"""Compare a regenerated output file with the shipped copy in results/.

Policy (also stated in README.md, ENVIRONMENT.txt, REPLAY_RECEIPT.md and the CI workflow):
1. Byte-for-byte equality passes outright.
2. Files marked "exact" below must match byte for byte: the interval (Arb) and exact-rational certificate
   (constants.json, certify_constants.txt), the multiple-precision strip check and the seeded sampling check.
3. The other outputs are floating-point quadrature. The two files are split into tokens (runs of non-space characters,
   with commas as separators). The token sequences must have the same length; every non-numeric token (labels, column
   names, verdict lines) must be identical; integers must be identical; a decimal token x in the shipped file and y in
   the new file must satisfy |x - y| <= tol * max(1, |x|), with tol declared per file:
     quadrature-20.txt, quadrature-30.txt, lens-18.txt, lens-26.txt   1e-6  (printed with 9 decimals; quoted with 6)
     kink_check.txt                                                    5e-4  (quoted with 4 decimals)
     wall-acceleration.txt                                             1e-6  (quoted with 4-5 digits)
     tangency.txt, flat_contact.csv                                    1e-8
   Each tolerance is below the precision at which the value is quoted in the paper.
No output prints interpreter, environment or timing fields (results/interpreter.txt and results/exit_codes.txt are
records of the archived run and are not compared). Usage: compare_outputs.py SHIPPED NEW. Exit 0 when the files
agree, 1 otherwise. No assert (same behaviour under python -O).
"""
import os
import re
import sys

EXACT = {'constants.json', 'certify_constants.txt', 'strip_check.txt', 'sampling.txt'}
TOL = {'quadrature-20.txt': 1e-6, 'quadrature-30.txt': 1e-6, 'lens-18.txt': 1e-6, 'lens-26.txt': 1e-6,
       'kink_check.txt': 5e-4, 'wall-acceleration.txt': 1e-6, 'tangency.txt': 1e-8, 'flat_contact.csv': 1e-8}
DEC = re.compile(r'^[+-]?(\d+\.\d*|\.\d+)([eE][+-]?\d+)?$')


def tokens(text):
    return [t for t in re.split(r'[\s,]+', text) if t]


def main(argv):
    name = os.path.basename(argv[1])
    old_b, new_b = open(argv[1], 'rb').read(), open(argv[2], 'rb').read()
    if old_b == new_b:
        print(f'{name}: outputs match byte for byte')
        return 0
    if name in EXACT or name not in TOL:
        print(f'COMPARISON FAILED: {name} must match byte for byte')
        return 1
    tol = TOL[name]
    a, b = tokens(old_b.decode('utf-8')), tokens(new_b.decode('utf-8'))
    if len(a) != len(b):
        print(f'COMPARISON FAILED: {name}: token counts differ ({len(a)} vs {len(b)})')
        return 1
    worst, n = 0.0, 0
    for i, (x, y) in enumerate(zip(a, b)):
        if x == y:
            continue
        if DEC.match(x) and DEC.match(y):
            fx, fy = float(x), float(y)
            d = abs(fx - fy) / max(1.0, abs(fx))
            if d <= tol:
                worst, n = max(worst, d), n + 1
                continue
        print(f'COMPARISON FAILED: {name} at token {i}: {x!r} vs {y!r} (declared tolerance {tol:g})')
        return 1
    print(f'{name}: outputs match within the declared tolerance {tol:g}: {n} decimal tokens differ, largest scaled difference {worst:.3g}; all other tokens identical')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
