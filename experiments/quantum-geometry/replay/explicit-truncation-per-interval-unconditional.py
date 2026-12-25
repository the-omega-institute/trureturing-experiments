#!/usr/bin/env python3
"""Per-interval certificate of the book on the unconditional track: [2, N] with K' zeros (Proposition B of
explicit-truncation-per-zero-and-n0-certificate.md, variant 'abs', track 'U').

Companion program of guinand-weil-mass-bound-unconditional.md in this directory, which reports the run
[2, 5302] with K' = 20400.  The archived program explicit-truncation-per-zero-and-n0-certificate.py (SHA-256
checked below) is loaded by default from the directory of this program; --orig PATH gives another location.

Usage:  python3 explicit-truncation-per-interval-unconditional.py N KP [--orig PATH] [--cache DIR]
        (N = 0: compute and cache the zeros only)
Zeros: the first KP ordinates of acb.zeta_zeros (200-bit), cached in the file zeros-KP.txt (one ball per line) of
the directory DIR, by default the current working directory.  Run the program from a directory outside the
repository, or pass --cache DIR, so that the cache is not written into the repository.  An existing cache file is
read as it is and extended if it is shorter than KP; delete it to recompute the zeros.
Assumption (Z) of explicit-truncation-per-zero-and-n0-certificate.md: these are all zeros with
0 < Im rho <= gamma_KP, each simple and on the critical line.  The tail mass R(gamma_K) comes from the frozen
total 2 + gamma_E - log 4 pi (actual_complex_pairWeight_hasSum) minus the computed zeros; above gamma_KP the
U-track supremum allows zeros off the line.
Progress lines go to stdout; the last line is "RESULT: as stated" (exit 0) or "RESULT: FAILED" (exit 1).
"""
import hashlib
import importlib.util
import os
import sys
import time

import flint
from flint import arb, acb

HERE = os.path.dirname(os.path.abspath(__file__))
ORIG_SHA = 'ec5c320c07308d5821ce50825978b07a580d96c2938e71911327fe29c3ab5071'
FAILURES = []
T_START = time.time()


def say(msg):
    print(msg, flush=True)


def ok(msg):
    say(f"[ok] {msg}" if not FAILURES else f"[not asserted after a failure] {msg}")


def check(cond, step, msg):
    if cond:
        return True
    FAILURES.append((step, msg))
    say(f"FAIL [{step}] {msg}")
    say("RESULT: FAILED")
    sys.exit(1)


def finish():
    say("RESULT: FAILED" if FAILURES else "RESULT: as stated")
    sys.exit(1 if FAILURES else 0)


def elapsed():
    return f"{time.time() - T_START:.0f}s"


def load_orig(path):
    data = open(path, 'rb').read()
    h = hashlib.sha256(data).hexdigest()
    check(h == ORIG_SHA, 'provenance', f'SHA-256 of {path} is {h}, expected {ORIG_SHA}')
    spec = importlib.util.spec_from_file_location('etpz', path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.check, m.ok, m.finish = check, ok, finish
    return m


def zeros(KP, cache):
    """First KP ordinates (200-bit computation, cached), as balls at the working precision."""
    lines = []
    if os.path.exists(cache):
        lines = open(cache).read().split('\n')
        lines = [s for s in lines if s.strip()]
    if len(lines) < KP:
        old = flint.ctx.prec
        flint.ctx.prec = 200
        with open(cache, 'a') as f:
            i = len(lines) + 1
            while i <= KP:
                m = min(200, KP + 1 - i)
                for z in acb.zeta_zeros(i, m):
                    check(z.real == arb(1) / 2, 'zeros', f'zero {i} is not returned on the critical line')
                    s = z.imag.str(70, radius=True)
                    f.write(s + '\n')
                    lines.append(s)
                f.flush()
                i += m
                if (i - 1) % 2000 == 0 or i > KP:
                    say(f"  zeros: {i - 1} computed, gamma = {lines[-1][:20]}  ({elapsed()})")
        flint.ctx.prec = old
    G = [arb(s) for s in lines[:KP]]
    for j in range(1, len(G)):
        check(G[j - 1] < G[j], 'zeros', f'ordinates not increasing at {j}')
    return G


def uniform_abs(M, run, N, tr, Kp, label):
    """Run.uniform of the archived program for variant 'abs', without its comparison with a stored expectation,
    with progress lines."""
    t0 = time.time()
    best, rows = run.node_threshold(N, tr, 'abs', Kp)
    check(best is not None, label, f'node {N} never passes')
    Ku = best[1]
    say(f"  node {N}: threshold {Ku} (parameter set {best[0]})  ({elapsed()})")
    witness = [N]
    rounds = 0
    while True:
        fails, nper = [], 0
        for n in range(2, N):
            how = run.node_passes_from(n, tr, 'abs', Kp, Ku)
            if how is None:
                fails.append(n)
            elif how == 'per-zero':
                nper += 1
            if n % 500 == 0:
                say(f"  K = {Ku}: nodes up to {n} scanned, {len(fails)} fail, {nper} per-zero  ({elapsed()})")
        rounds += 1
        if not fails:
            break
        say(f"  K = {Ku}: nodes {fails[:20]}{'...' if len(fails) > 20 else ''} fail, trying K = {Ku + 1}")
        witness = fails
        Ku += 1
    check(any(run.strict_fail_at(w, tr, 'abs', Kp, Ku - 1) for w in witness), label,
          f'no node of {witness} fails strictly at K = {Ku - 1}: threshold {Ku} not shown minimal')
    ext = [n for n in range(2, N + 1)
           if not any(M.passes(run.cert(n, par).book_cert(Kp, tr)) for par in M.PLIST)]
    check(not ext, label, f"nodes {ext[:20]} fail the book certificate at K' = {Kp}: K > K' not covered")
    who = f"node {witness[0]}" if len(witness) == 1 else f"some node of {witness[:10]}"
    return Ku, nper, who, rounds, time.time() - t0


def main():
    args = sys.argv[1:]
    N, KP = int(args[0]), int(args[1])
    path = os.path.join(HERE, 'explicit-truncation-per-zero-and-n0-certificate.py')
    if '--orig' in args:
        path = args[args.index('--orig') + 1]
    cache_dir = os.getcwd()
    if '--cache' in args:
        cache_dir = args[args.index('--cache') + 1]
    M = load_orig(path)
    os.makedirs(cache_dir, exist_ok=True)
    G = zeros(KP, os.path.join(cache_dir, f'zeros-{KP}.txt'))
    R = M.tail_masses(G)
    ok(f"zeros: the first {KP} ordinates from acb.zeta_zeros are on the critical line as returned and strictly "
       f"increasing; gamma_{KP} = {G[-1].str(15)}  ({elapsed()})")
    if N == 0:
        finish()
    run = M.Run((G, R))
    label = f"[2,{N}] abs U K'={KP}"
    Ku, nper, who, rounds, secs = uniform_abs(M, run, N, 'U', KP, label)
    ok(f"per-zero certificate {label}: threshold {Ku} (gamma_{Ku} = {G[Ku - 1].str(10)}); at K = {Ku - 1} {who} "
       f"fails for all eight parameter sets and both certificates (lower end points above h0); {nper} nodes use the "
       f"per-zero part at K = {Ku}; every node passes the book certificate at K' = {KP}; {rounds} scan(s)  "
       f"({secs:.0f}s, total {elapsed()})")
    finish()


if __name__ == '__main__':
    main()
