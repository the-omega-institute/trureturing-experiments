#!/usr/bin/env python3
"""核对：l0_check.py 里的函数（原文 §9.1 的 Lean 定义写成递归子）在 minikernel 中化简出的值，等于独立写的 Python 函数。小范围，单进程。"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import l0_check as L
from minikernel import *
from math import isqrt, factorial
sys.setrecursionlimit(400000)
t0 = time.time()

def num(k):
    t = ZERO
    for _ in range(k): t = S(t)
    return t
def to_int(t):
    k = 0
    while True:
        t = whnf(t)
        if t is ZERO: return k
        f, a = spine(t)
        assert f is SUCC and len(a) == 1, show(t)[:80]
        t = a[0]; k += 1
def to_bool(t):
    t = whnf(t)
    assert t is TT or t is FF, show(t)[:80]
    return t is TT

R = range
tests = [
    ('add', L.add, R(5), R(5), lambda a, b: a + b, to_int), ('mul', L.mul, R(5), R(5), lambda a, b: a * b, to_int),
    ('eqb', L.eqb, R(6), R(6), lambda a, b: a == b, to_bool), ('leb', L.leb, R(6), R(6), lambda a, b: a <= b, to_bool),
    ('pw', L.pw, R(4), R(5), lambda a, b: a ** b, to_int),
    ('rhsA', L.rhsA, R(4), R(5), lambda e, n: sum(e ** j * factorial(n) // factorial(j) for j in range(n + 1)), to_int),
    ('dvdb', L.dvdb, R(1, 5), R(9), lambda j, l: l % j == 0, to_bool),
    ('cmb', L.cmb, R(1, 5), R(13), lambda m, l: all(l % j == 0 for j in range(1, m + 1)), to_bool),
    ('md', L.md, R(1, 6), R(12), lambda m, c: c % m, to_int)]
for name, f, xs, ys, g, conv_ in tests:
    n = 0
    for x in xs:
        for y in ys:
            assert conv_(f(num(x), num(y))) == g(x, y), (name, x, y); n += 1
    print('%-5s %3d values agree' % (name, n))
for name, f, xs, g in [('fact', L.fact, R(6), factorial), ('isq', L.isq, R(20), isqrt), ('bl', L.bl, R(20), int.bit_length)]:
    for x in xs: assert to_int(f(num(x))) == g(x), (name, x)
    print('%-5s %3d values agree' % (name, len(xs)))
print('Rpsi 0, Rpsi 1 evaluate to true:', to_bool(L.Rpsi(num(0))), to_bool(L.Rpsi(num(1))))
print('seconds %.1f' % (time.time() - t0))
