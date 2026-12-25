#!/usr/bin/env python3
"""Part D of fold_check.py (sentences with 3 nested tower quantifiers) and its negative controls.

fold_check.py stopped in part D with RecursionError: the translated formulas are conjunctions nested more than 1000
deep.  This is a limit of the interpreter, not a mismatch.  Here the same functions run with a larger recursion limit.
"""
import sys
import threading
import fold_check as fc

out = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


def main():
    tmax = float(sys.argv[1])
    n, tr, bad, sk, first, dt = fc.run(seed=4, cases=400, depth_t=3, free_t=0, depth_n=0, size=2, want_ext=3, tmax=tmax)
    log('D. sentences, tower quantifier depth 3: %d cases, %d true, %d mismatches, %d skipped (DNF too big), %.0fs'
        % (n, tr, bad, sk, dt))
    if first:
        log('   first mismatch:', first)
    n, tr, bad, sk, first, dt = fc.run(seed=14, cases=400, depth_t=3, free_t=1, depth_n=0, size=2, want_ext=3, tmax=tmax)
    log('E. one free tower variable, depth 3: %d cases, %d true, %d mismatches, %d skipped (DNF too big), %.0fs'
        % (n, tr, bad, sk, dt))
    if first:
        log('   first mismatch:', first)
    n, tr, bad, sk, first, dt = fc.run(seed=5, cases=3000, depth_t=1, free_t=2, depth_n=0, size=3, nf=1, tmax=tmax / 2)
    log('control: near radius R instead of 2R, random formulas: %d cases, %d mismatches (see fold_targeted T2)' % (n, bad))
    n, tr, bad, sk, first, dt = fc.run(seed=6, cases=8000, depth_t=1, free_t=1, depth_n=1, size=3, same_local=False,
                                       tmax=tmax / 2)
    log('control: windows with different local sentences, random formulas: %d cases, %d mismatches' % (n, bad))
    if first:
        log('   example:', first)


if __name__ == '__main__':
    sys.setrecursionlimit(200000)
    threading.stack_size(512 * 1024 * 1024)
    t = threading.Thread(target=main)
    t.start()
    t.join()
