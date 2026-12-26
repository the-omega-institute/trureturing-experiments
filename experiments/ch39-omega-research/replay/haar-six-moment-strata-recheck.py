"""Overall check for haar-six-moment-involution-strata.md.

Runs, one after the other, the two programs that lie next to this file:
    haar-six-moment-strata-identities.py    the identities of the proof, exact
    haar-six-moment-strata-direct.py        rank counts from the definition: all rays over small prime fields, and
                                            integer points (a consistency check, not a proof)
and then fifteen controls: runs in which one formula, or the predicted set, is changed on purpose.  A control counts as
passed only if the changed program finishes, prints RESULT: FAILED and exits with code 1.

    python haar-six-moment-strata-recheck.py [--quick]

--quick uses only the prime 19 in the second program.  Can be started from any directory.  Needs python-flint and
numpy; about two minutes, about half a minute with --quick.
The last line is RESULT: as stated (exit code 0) or RESULT: FAILED (exit code 1)."""
import os
import platform
import subprocess
import sys
import time

import flint
import numpy

HERE = os.path.dirname(os.path.abspath(__file__))
IDENTITIES, DIRECT = 'haar-six-moment-strata-identities.py', 'haar-six-moment-strata-direct.py'
CONTROLS = [(IDENTITIES, ['--alter', name], text) for name, text in (
    ('matrix', 'the sign of one block of the matrix'),
    ('split', 'one row of the plus part is counted as a minus row'),
    ('rows', 'the coefficient 9/5 in the row combination becomes 8/5'),
    ('plane', 'the sign of d in one plane form'),
    ('coupling', 'the right-hand side of the coupling rows is halved'),
    ('quartic', 'J_1 and J_2 are exchanged in the quartic'),
    ('case-I', '29 becomes 28 in the polynomial 8t^2 - 29t + 11'),
    ('case-II', '1 + P - Q becomes 1 - P + Q'),
    ('minus', 'Delta becomes 2 Delta in the cross product'),
    ('determinant', '9 becomes 4 in the determinant on the 16 lines'),
    ('kernel', 'one sign in the explicit kernel vectors'),
    ('octahedral', 'one sign in the action of 1 + i'))]
CONTROLS += [(DIRECT, ['--primes', '19', '--alter', name], text) for name, text in (
    ('omit-lines', 'the coordinate lines are left out of the prediction'),
    ('omit-points', 'the 16 points are left out of the prediction'),
    ('swap-sign', 'the sign of one block of the matrix'))]


def run(name, options):
    start = time.time()
    p = subprocess.run([sys.executable, os.path.join(HERE, name), *options], capture_output=True, text=True)
    lines = p.stdout.rstrip().split('\n')
    return p.returncode, lines, p.stderr, time.time() - start


def main():
    quick = '--quick' in sys.argv[1:]
    print(f'Python {platform.python_version()}, python-flint {flint.__version__}, numpy {numpy.__version__}')
    good = True
    for name, options in ((IDENTITIES, []), (DIRECT, ['--primes', '19'] if quick else [])):
        code, lines, err, seconds = run(name, options)
        ok = code == 0 and lines[-1] == 'RESULT: as stated' and not any(v.startswith('FAIL') for v in lines)
        good = good and ok
        print(f'\n== {name} {" ".join(options)}')
        print('\n'.join('   ' + v for v in lines))
        if err:
            print(err)
        print(f'   exit code {code}, {seconds:.1f} s: {"passed" if ok else "NOT PASSED"}', flush=True)
    print('\n== controls: each changed program must finish and report failure')
    for name, options, text in CONTROLS:
        code, lines, err, seconds = run(name, options)
        ok = code == 1 and lines[-1] == 'RESULT: FAILED' and not err
        good = good and ok
        failed = sum(v.startswith('FAIL') for v in lines)
        print(f'   {"passed    " if ok else "NOT PASSED"} {name[len("haar-six-moment-strata-"):-3]} {options[-1]}: {text}; '
              f'{failed} checks fail, exit code {code}, {seconds:.1f} s', flush=True)
        if err:
            print(err)
    print('\nRESULT: as stated' if good else '\nRESULT: FAILED')
    return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
