#!/usr/bin/env python3
"""Second enumeration of the connected pieces with at most seven hidden vertices; see radial-cone-lower-end-gluing.md, section 6.

    python3 radial-cone-lower-end-gluing-second-reader-seven.py             graph lists, class values, all pieces with at most six
    python3 radial-cone-lower-end-gluing-second-reader-seven.py k/8         part k = 1, ..., 8 of the pieces with seven
    python3 radial-cone-lower-end-gluing-second-reader-seven.py --mutate    a wrong class value; has to end with RESULT: FAILED

Shares no code with radial-cone-lower-end-gluing-certificate.py and radial-cone-lower-end-gluing-pieces.c.  The pieces are
visited by radial-cone-lower-end-gluing-second-reader-seven.c.  A graph is listed when its edge mask is the smallest among all
its relabellings.  For every graph all multisets of three nonempty attachment sets are visited, without using automorphisms.
The class values are compared with direct sums over the twelve rays.  The 108 inequalities are computed again by
radial-cone-lower-end-gluing-second-reader-check.py from all sets of eleven generators.

Python standard library and a C compiler; integers only; the executable lives in a temporary directory.
The last line is 'RESULT: as stated' (exit status 0) or 'RESULT: FAILED' (exit status 1).
"""
import importlib.util
import os
import subprocess
import sys
import tempfile
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = 'radial-cone-lower-end-gluing-second-reader-'
GRAPHS = {1: 1, 2: 1, 3: 2, 4: 6, 5: 21, 6: 112, 7: 853}
args = sys.argv[1:]
MUTATE = args == ['--mutate']
PART = None
if args and not MUTATE:
    PART = tuple(int(x) for x in args[0].split('/'))
    if len(args) != 1 or len(PART) != 2 or not 1 <= PART[0] <= PART[1]:
        sys.exit('usage: %s [k/parts | --mutate]' % sys.argv[0])
bad = []


def say(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        bad.append(text)


def inequalities():
    """the 108 inequalities, from the other second-reader program"""
    sys.dont_write_bytecode = True
    old, sys.argv = sys.argv, sys.argv[:1]
    spec = importlib.util.spec_from_file_location('second_reader', os.path.join(HERE, NAME + 'check.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.argv = old
    rows = mod.facets(mod.build_generators())
    bad.extend(mod.bad)
    return sorted(rows)


def connected_labelled(n):
    """number of connected graphs on n labelled vertices, by splitting off the component of one vertex"""
    c = [0, 1]
    for k in range(2, n + 1):
        c.append(2 ** comb(k, 2) - sum(comb(k - 1, j - 1) * c[j] * 2 ** comb(k - j, 2) for j in range(1, k)))
    return c[n]


def main():
    if MUTATE:
        print('deliberately broken: class O also counts colourings in which B and C lie in one component')
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'seven')
        flags = ['-DBROKEN'] if MUTATE else []
        subprocess.run([os.environ.get('CC', 'cc'), '-O2'] + flags + ['-o', exe, os.path.join(HERE, NAME + 'seven.c')], check=True)

        def run(*a):
            return [int(x) for x in subprocess.run([exe] + [str(x) for x in a], capture_output=True, text=True, check=True).stdout.split()]

        def check(m, rows, k, parts):
            n, graphs, done, negative, zero, largest = run('check', m, rows, k, parts)
            want = len(range(k - 1, GRAPHS[m], parts))
            say(n == 108 and graphs == want and done == graphs * comb(2 ** m + 1, 3) and negative == 0,
                'pieces with %d hidden vertices%s: %d graphs, %d multisets of attachment sets, %d values below zero, %d values zero, largest class value %d'
                % (m, '' if parts == 1 else ', part %d of %d' % (k, parts), graphs, done, negative, zero, largest))

        if PART is None:
            for m in range(1, 8):
                g, l = run('graphs', m)
                say(g == GRAPHS[m] and l == connected_labelled(m), 'connected graphs with %d vertices: %d, labelled %d' % (m, g, l))
            for m, count in ((1, 0), (2, 0), (3, 0), (4, 0), (5, 200), (6, 40), (7, 12)):
                done, wrong = run('test', m, count, 7)
                say(done == (count or GRAPHS[m] * comb(2 ** m + 1, 3)) and wrong == 0,
                    'class values against direct sums over the rays, %d hidden: %s%d pieces, %d different' % (m, 'random, ' if count else 'all ', done, wrong))
        if not MUTATE:
            rows = os.path.join(tmp, 'rows.txt')
            with open(rows, 'w') as f:
                f.writelines(' '.join(map(str, r)) + '\n' for r in inequalities())
            if PART:
                check(7, rows, *PART)
            else:
                for m in range(1, 7):
                    check(m, rows, 1, 1)
    if bad:
        print('failed checks: %d' % len(bad))
    print('RESULT: ' + ('FAILED' if bad else 'as stated'))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
