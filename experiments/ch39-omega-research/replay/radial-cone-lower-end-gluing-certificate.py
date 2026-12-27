#!/usr/bin/env python3
"""Exact checks for radial-cone-lower-end-gluing.md (Python standard library and a C compiler).

    python3 radial-cone-lower-end-gluing-certificate.py                 everything except seven hidden vertices
    python3 radial-cone-lower-end-gluing-certificate.py --seven k/n     part k of n (k = 1..n) of the pieces with seven hidden vertices
    python3 radial-cone-lower-end-gluing-certificate.py --list          print the 108 inequalities of the cone and stop
    python3 radial-cone-lower-end-gluing-certificate.py --mutate NAME   deliberately broken input; has to end with RESULT: FAILED
                                                                        NAME is one of  row  table  product  star

All arithmetic is in integers and fractions.  The C program radial-cone-lower-end-gluing-pieces.c is compiled into a
temporary directory; nothing is written next to the sources.  The last line is 'RESULT: as stated' (exit status 0) or
'RESULT: FAILED' (exit status 1).
"""
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
FAILED = []


def check(name, ok, info=''):
    print(('[ok]   ' if ok else '[FAIL] ') + name + (': ' + info if info else ''), flush=True)
    if not ok:
        FAILED.append(name)


# ---------------------------------------------------------------- section 1: rays, classes, class vectors
def W(r, s):
    return 2 if r == s else 0 if r // 4 == s // 4 else 1


def D(r, s):
    return int(r == s)


CLASSES = ['E', 'FAB', 'FAC', 'FBC', 'O', 'GAB', 'GAC', 'GBC', 'HAB', 'HAC', 'HBC', 'J']
REPS = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0), (0, 1, 2), (0, 0, 4), (0, 4, 0), (4, 0, 0), (0, 1, 4), (0, 4, 1), (4, 0, 1), (0, 4, 8)]
COUNT = [12, 36, 36, 36, 72, 96, 96, 96, 288, 288, 288, 384]
RAYS = range(12)


def class_of(a, b, c):
    co = (a // 4 == b // 4, a // 4 == c // 4, b // 4 == c // 4)
    eq = (a == b, a == c, b == c)
    if all(co):
        return 0 if all(eq) else 1 + eq.index(True) if any(eq) else 4
    if not any(co):
        return 11
    k = co.index(True)
    return 5 + k if eq[k] else 8 + k


def star(a, b, c):
    return sum(W(h, a) * W(h, b) * W(h, c) for h in RAYS)


def section1():
    n = [0] * 12
    for t in itertools.product(RAYS, repeat=3):
        n[class_of(*t)] += 1
    check('triples per class', n == COUNT and [class_of(*t) for t in REPS] == list(range(12)), ' '.join(map(str, n)))
    ok = all(W(r, s) ** 2 == 2 * D(r, s) + W(r, s) and D(r, s) * W(r, s) == 2 * D(r, s) for r in RAYS for s in RAYS)
    check('pointwise rules W^2 = 2D + W and D W = 2D', ok)
    ok = all(sum(W(r, h) * W(h, s) for h in RAYS) == 8 + 4 * D(r, s) for r in RAYS for s in RAYS) and all(sum(W(r, h) for h in RAYS) == 10 for r in RAYS)
    check('elimination of a vertex with at most two neighbours: 12, 10, 8 + 4D', ok)
    vals = [star(*t) for t in REPS]
    ok = all(star(*t) == vals[class_of(*t)] for t in itertools.product(RAYS, repeat=3))
    check('three-legged star is a class function', ok and vals == [16, 8, 8, 8, 8, 10, 10, 10, 6, 6, 6, 6], ' '.join(map(str, vals)))


# ---------------------------------------------------------------- section 2: the linear identities
PAIR = ((0, 1), (0, 2), (1, 2))


def lin(**kw):
    """linear form on class vectors; F, G, H stand for the sums over the three pairs"""
    v = [Fr(0)] * 12
    for k, c in kw.items():
        if k in ('F', 'G', 'H'):
            for i in range(3):
                v[{'F': 1, 'G': 5, 'H': 8}[k] + i] += c
        else:
            v[CLASSES.index(k)] += c
    return v


def add(*terms):
    out = [Fr(0)] * 12
    for c, v in terms:
        out = [a + c * b for a, b in zip(out, v)]
    return out


def dot(v, f):
    return sum(a * b for a, b in zip(v, f))


P1 = lin(E=12)
P2 = lin(F=36)
P3 = lin(G=96)
Q = lin(O=72)
P5 = lin(H=288)
P6 = lin(J=384)
MASS = add((1, P1), (1, P2), (1, P3), (1, Q), (1, P5), (1, P6))
LOWER = add((1, P1), (-3, P2), (1, P3), (7, Q), (-1, P5), (1, P6))
UPPER = add((24, P1), (32, P2), (2, P3), (6, P5), (-84, Q), (-9, P6))
UP1 = add((24, P1), (-8, P2), (-8, Q), (4, P5), (-6, P6))
UP2 = add((6, P3), (6, P5), (-16, P2), (-24, Q), (-9, P6))
T = lin(E=1, F=-1, O=2)
BS = [lin(**{'O': 1, 'F' + p: -1, 'G' + p: 1, 'H' + p: -1}) for p in ('AB', 'AC', 'BC')]
XI = lin(O=1, J=2, H=-1)
MASS_A = add((12, T))                    # three terminals in one T component
MASS_B = lin(F=48, O=-144)               # three terminals in one coset, exactly two T components
MASS_C = add((1, P3), (Fr(-1, 3), P5))   # exactly two terminals in one coset, these two in one T component


def table_forms():
    """per pair: probability of equal rays and of orthogonal rays, as linear forms"""
    out = []
    for i in range(3):
        same = [Fr(0)] * 12
        orth = [Fr(0)] * 12
        for k, t in enumerate(REPS):
            a, b = t[PAIR[i][0]], t[PAIR[i][1]]
            if a == b:
                same[k] += COUNT[k]
            elif a // 4 == b // 4:
                orth[k] += COUNT[k]
        out.append((same, orth))
    return out


def section2():
    rhs = add((12, T), (96, BS[0]), (96, BS[1]), (96, BS[2]), (192, XI))
    check('lower form = 12 T + 96 (B_AB + B_AC + B_BC) + 192 Xi', rhs == LOWER)
    check('three times the upper form = 3 L1 + L2 + 102 b', add((3, UPPER)) == add((3, UP1), (1, UP2), (102, MASS_B)))
    check('L1 = 288 (T - 4 Xi)', UP1 == add((288, T), (-1152, XI)))
    short = add((8, Q), (3, P6), (-2, P5))
    ok = short == add((576, XI)) and add((1, MASS_C), (-2, MASS_B)) == add((96, BS[0]), (96, BS[1]), (96, BS[2]))
    ok = ok and LOWER == add((1, MASS_A), (1, MASS_C), (-2, MASS_B), (Fr(1, 3), short)) and UP1 == add((24, MASS_A), (-2, short))
    check('in probabilities: L = a + (c - 2 b) + (8 q + 3 p6 - 2 p5)/3 and L1 = 24 a - 2 (8 q + 3 p6 - 2 p5)', ok)
    # one W edge attached to every terminal, the leaves are the new terminals: T' = 8 T, Xi' = 2 T - 8 Xi
    members = {k: [] for k in range(12)}
    for t in itertools.product(RAYS, repeat=3):
        members[class_of(*t)].append(t)
    ok = True
    for k in range(12):
        f = [sum(W(r[0], t[0]) * W(r[1], t[1]) * W(r[2], t[2]) for t in members[k]) for r in REPS]
        old = [int(i == k) for i in range(12)]
        ok = ok and dot(T, f) == 8 * dot(T, old) and dot(XI, f) == 2 * dot(T, old) - 8 * dot(XI, old)
    check("a W edge attached to every terminal: T' = 8 T and Xi' = 2 T - 8 Xi on all twelve classes", ok)
    # with the three tables imposed the forms depend on q only
    tf = table_forms()
    same = add(*[(Fr(1, 3), s) for s, _ in tf])
    orth = add(*[(Fr(1, 3), o) for _, o in tf])

    def reduce(form):
        # find x, y, z, t with form = x (same - 23/200 mass) + y (orth - 9/40 mass) + z mass + t q
        S = add((1, same), (Fr(-23, 200), MASS))
        O = add((1, orth), (Fr(-9, 40), MASS))
        cols = [S, O, MASS, Q]
        M = [[c[i] for c in cols] + [form[i]] for i in range(12)]
        r = 0
        for c in range(4):
            p = next(i for i in range(r, 12) if M[i][c] != 0)
            M[r], M[p] = M[p], M[r]
            M[r] = [x / M[r][c] for x in M[r]]
            for i in range(12):
                if i != r:
                    M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
            r += 1
        return None if any(M[i][4] != 0 for i in range(4, 12)) else (M[2][4], M[3][4])

    lo, up = reduce(LOWER), reduce(UPPER)
    check('three tables: lower form = 12 q - 7/20', lo == (Fr(-7, 20), 12))
    check('three tables: upper form = 123/25 - 120 q', up == (Fr(123, 25), -120))


# ---------------------------------------------------------------- section 4: the cone with 19 generators
R = [(s - 6) // 2 for s in (16, 8, 8, 8, 8, 10, 10, 10, 6, 6, 6, 6)]
PATTERN = {'1': '...', 'Wxy': 'W..', 'Wxz': '.W.', 'Wyz': '..W', 'WxyWxz': 'WW.', 'WxyWyz': 'W.W', 'WxzWyz': '.WW', 'WWW': 'WWW',
           'Dxy': 'D..', 'Dxz': '.D.', 'Dyz': '..D', 'DxyW': 'DW.', 'DxzW': 'WD.', 'DyzW': 'W.D', 'D3': 'DD.'}
NAMES = list(PATTERN) + ['R', 'RWxy', 'RWxz', 'RWyz']


def generators():
    out = {}
    for n, p in PATTERN.items():
        v = []
        for t in REPS:
            x = 1
            for ch, (i, j) in zip(p, PAIR):
                x *= W(t[i], t[j]) if ch == 'W' else D(t[i], t[j]) if ch == 'D' else 1
            v.append(x)
        out[n] = v
    for n in ('1', 'Wxy', 'Wxz', 'Wyz'):
        out['R' if n == '1' else 'R' + n] = [a * b for a, b in zip(R, out[n])]
    return out


GEN = generators()


def combo(d):
    return [sum(c * GEN[n][k] for n, c in d.items()) for k in range(12)]


def rename(n, s):
    """generator n after replacing position i by s[i]"""
    lab = 'xyz'
    pr = {'xy': (0, 1), 'xz': (0, 2), 'yz': (1, 2)}

    def pn(q):
        a, b = sorted((s[pr[q][0]], s[pr[q][1]]))
        return lab[a] + lab[b]

    if n in ('1', 'WWW', 'D3', 'R'):
        return n
    if n[0] == 'R':
        return 'RW' + pn(n[2:])
    if n[0] == 'D':
        return 'D' + pn(n[1:3]) + n[3:]
    if len(n) == 3:
        return 'W' + pn(n[1:])
    a, b = sorted((pn(n[1:3]), pn(n[4:])))
    return 'W' + a + 'W' + b


# products: the rules of section 4 of the note
def mul_pattern(a, b):
    """product of two patterns (letters per pair) as a nonnegative combination of patterns"""
    out = {'': 1}
    for x, y in zip(a, b):
        new = {}
        opts = {'.': 1} if x == y == '.' else {'W': 1, 'D': 2} if x == y == 'W' else {'D': 1} if x == y == 'D' or '.' in (x, y) and 'D' in (x, y) else {'W': 1} if '.' in (x, y) else {'D': 2}
        for k, c in out.items():
            for o, e in opts.items():
                new[k + o] = new.get(k + o, 0) + c * e
        out = new
    res = {}
    for k, c in out.items():
        n, f = normal(k)
        res[n] = res.get(n, 0) + c * f
    return res


def normal(p):
    """a word of three letters as factor times one of the 15 named patterns"""
    d = p.count('D')
    if d >= 2:
        return 'D3', 2 ** p.count('W')
    if d == 1:
        i = p.index('D')
        w = p.count('W')
        nm = ('Dxy', 'Dxz', 'Dyz')[i]
        if w == 0:
            return nm, 1
        if w == 1:
            return nm + 'W', 1
        return None, None                 # handled in expand: W_xz W_yz on x = y is W^2
    return next(k for k, v in PATTERN.items() if v == p), 1


def expand(p):
    """word with one D and two W: on the diagonal the two W coincide, W^2 = W + 2D"""
    if p.count('D') == 1 and p.count('W') == 2:
        nm = ('Dxy', 'Dxz', 'Dyz')[p.index('D')]
        return {nm + 'W': 1, 'D3': 2}
    n, f = normal(p)
    return {n: f}


def words(a, b):
    out = {'': 1}
    for x, y in zip(a, b):
        if x == '.':
            o = {y: 1}
        elif y == '.':
            o = {x: 1}
        elif x == y == 'W':
            o = {'W': 1, 'D': 2}
        elif x == y == 'D':
            o = {'D': 1}
        else:
            o = {'D': 2}
        out = {k + l: c * e for k, c in out.items() for l, e in o.items()}
    return out


R_TIMES = {'1': {'R': 1}, 'Wxy': {'RWxy': 1}, 'Wxz': {'RWxz': 1}, 'Wyz': {'RWyz': 1},
           'Dxy': {'Dxy': 1, 'DxyW': 1, 'D3': 2}, 'Dxz': {'Dxz': 1, 'DxzW': 1, 'D3': 2}, 'Dyz': {'Dyz': 1, 'DyzW': 1, 'D3': 2},
           'DxyW': {'DxyW': 2, 'D3': 6}, 'DxzW': {'DxzW': 2, 'D3': 6}, 'DyzW': {'DyzW': 2, 'D3': 6}, 'D3': {'D3': 5},
           'WxyWxz': {'DxyW': 4, 'DxzW': 4, 'DyzW': 2}, 'WxyWyz': {'DxyW': 4, 'DyzW': 4, 'DxzW': 2}, 'WxzWyz': {'DxzW': 4, 'DyzW': 4, 'DxyW': 2},
           'WWW': {'DxyW': 4, 'DxzW': 4, 'DyzW': 4, 'D3': 16}}
R_SQUARE = {'R': 1, 'DxyW': 2, 'DxzW': 2, 'DyzW': 2, 'D3': 8}


def acc(out, d, f=1):
    for k, c in d.items():
        out[k] = out.get(k, 0) + f * c
    return out


def product(m, n):
    """product of two generators as a combination of generators, by the rules only"""
    rm, rn = m[0] == 'R', n[0] == 'R'
    pm, pn = (m[1:] or '1') if rm else m, (n[1:] or '1') if rn else n
    pat = {}
    for w, c in words(PATTERN[pm], PATTERN[pn]).items():
        acc(pat, expand(w), c)
    out = {}
    if not rm and not rn:
        return pat
    for k, c in pat.items():
        if rm and rn:
            for g, e in R_SQUARE.items():
                if g == 'R':
                    acc(out, R_TIMES[k], c * e)
                else:
                    acc(out, product(g, k), c * e)
        else:
            acc(out, R_TIMES[k], c)
    return out


# the table of section 4: mass, 72 w_O, T, (B_AB, B_AC, B_BC), Xi, lower form, upper form, L1, L2, b
FORMS = {
    '1': (1728, 72, 0, (0, 0, 0), 0, 0, 0, 0, 0, 0),
    'Wxy': (1440, 0, 0, (0, 0, 0), 0, 0, 3648, 0, 1152, 96),
    'WxyWxz': (1200, 0, 4, (2, 2, 0), 1, 624, 384, 0, 1152, 0),
    'WWW': (1056, 0, 8, (2, 2, 2), 2, 1056, 0, 0, 0, 0),
    'Dxy': (144, 0, 0, (0, 0, 0), 0, 0, 1632, 0, 0, 48),
    'DxyW': (120, 0, 2, (1, 0, 0), 0, 120, 768, 576, 576, 0),
    'D3': (12, 0, 1, (0, 0, 0), 0, 12, 288, 288, 0, 0),
    'R': (816, 72, 4, (2, 2, 2), 1, 816, 0, 0, 0, 0),
    'RWxy': (960, 0, 8, (2, 2, 2), 0, 672, 6720, 2304, 3456, 96),
}


def forms_table():
    seen, bad = set(), []
    for base, (mass, q, t, b, xi, lo, up, l1, l2, tw) in FORMS.items():
        for s in itertools.permutations(range(3)):
            n = rename(base, s)
            seen.add(n)
            moved = [None] * 3
            for k, (i, j) in enumerate(PAIR):
                moved[PAIR.index(tuple(sorted((s[i], s[j]))))] = b[k]
            g = GEN[n]
            got = [dot(f, g) for f in (MASS, Q, T)] + [dot(f, g) for f in BS] + [dot(f, g) for f in (XI, LOWER, UPPER, UP1, UP2, MASS_B)]
            if got != [mass, q, t] + moved + [xi, lo, up, l1, l2, tw]:
                bad.append(n)
    return seen == set(NAMES) and not bad, bad


def section4(mutate):
    if mutate == 'product':
        R_SQUARE['D3'] = 9
    if mutate == 'star':
        for n in ('R', 'RWxy', 'RWxz', 'RWyz'):
            GEN[n] = [x + (k == 4) for k, x in enumerate(GEN[n])]
    ok = all(combo(d) == [a * b for a, b in zip(R, GEN[k])] for k, d in R_TIMES.items()) and combo(R_SQUARE) == [a * a for a in R]
    check('rules for R times a pattern and for R^2', ok)
    bad, least = [], None
    for m, n in itertools.combinations_with_replacement(NAMES, 2):
        d = product(m, n)
        if combo(d) != [a * b for a, b in zip(GEN[m], GEN[n])] or min(d.values()) < 0:
            bad.append((m, n))
    check('the cone is closed under pointwise products', not bad, '%d products of generators' % (19 * 20 // 2) if not bad else str(bad[:3]))
    check('star = 6 + 2 R', combo({'1': 6, 'R': 2}) == [star(*t) for t in REPS])
    forms = [('T', T), ('Xi', XI), ('lower form', LOWER), ('upper form', UPPER), ('L1', UP1), ('L2', UP2), ('b', MASS_B)] + [('B', b) for b in BS]
    forms += [('J-H', add((1, lin(J=1)), (-1, lin(**{'H' + p: 1})))) for p in ('AB', 'AC', 'BC')]
    low = {}
    for n, f in forms:
        low[n] = min([low.get(n, 10 ** 9)] + [dot(f, GEN[g]) for g in NAMES])
    check('linear forms on the 19 generators', all(v >= 0 for v in low.values()), 'least values ' + ' '.join('%s=%s' % kv for kv in low.items()))
    ok, wrong = forms_table()
    check('table of the linear forms on the generators', ok, ' '.join(wrong))
    zero = [g for g in NAMES if dot(LOWER, GEN[g]) == 0], [g for g in NAMES if dot(UPPER, GEN[g]) == 0]
    check('generators on which the lower and the upper form vanish', zero == (['1', 'Wxy', 'Wxz', 'Wyz', 'Dxy', 'Dxz', 'Dyz'], ['1', 'WWW', 'R']), '%s | %s' % (' '.join(zero[0]), ' '.join(zero[1])))
    # both ends are attained by mixtures of generator laws
    for name, mix, val in (('7/240', {'1': Fr(7, 10), 'Wxy': Fr(3, 40), 'Wxz': Fr(3, 40), 'Wyz': Fr(3, 40), 'Dxy': Fr(1, 40), 'Dxz': Fr(1, 40), 'Dyz': Fr(1, 40)}, Fr(7, 240)),
                           ('41/1000', {'1': Fr(429, 500), 'WWW': Fr(33, 400), 'R': Fr(119, 2000)}, Fr(41, 1000))):
        law = [Fr(0)] * 12
        for g, c in mix.items():
            z = dot(MASS, GEN[g])
            law = [a + c * x / z for a, x in zip(law, GEN[g])]
        ok = dot(MASS, law) == 1 and dot(Q, law) == val and all(dot(s, law) == Fr(23, 200) and dot(o, law) == Fr(9, 40) for s, o in table_forms())
        check('a law in the cone with the three tables and q = ' + name, ok)


# ---------------------------------------------------------------- section 5: elimination of a vertex with three neighbours
# (R factors, W factors) -> combination.  R factors 'xy' stands for R(h,x,y); W factors 'x' for W(h,x).
ELIM = {
    ('', ''): {'1': 12},
    ('', 'x'): {'1': 10},
    ('', 'xy'): {'1': 8, 'Dxy': 4},
    ('', 'xyz'): {'1': 6, 'R': 2},
    ('xy', ''): {'1': 4, 'Dxy': 20},
    ('xy', 'x'): {'1': 2, 'Wxy': 4, 'Dxy': 16},
    ('xy', 'xy'): {'Wxy': 8, 'Dxy': 20},
    ('xy', 'z'): {'1': 2, 'WxzWyz': 2, 'Dxy': 16},
    ('xy', 'xz'): {'Wxy': 2, 'Wxz': 2, 'WWW': 2, 'Dxy': 12},
    ('xy', 'xyz'): {'WxyWxz': 4, 'WxyWyz': 4, 'Dxy': 16, 'D3': 8},
    ('xy xz', ''): {'1': 2, 'WxyWxz': 2, 'Dxy': 4, 'Dxz': 4, 'D3': 32, 'R': 2},
    ('xy xz', 'x'): {'Wxy': 4, 'Wxz': 4, 'DxyW': 8, 'DxzW': 8, 'D3': 24, 'R': 2},
    ('xy xz', 'y'): {'Wxy': 2, 'WxyWxz': 2, 'DxyW': 4, 'DxzW': 4, 'D3': 24, 'R': 2, 'RWxy': 2},
    ('xy xz', 'xy'): {'Wxy': 4, 'WxyWxz': 4, 'Dxy': 4, 'DxyW': 8, 'DxzW': 8, 'D3': 32, 'RWxy': 4},
    ('xy xz', 'yz'): {'WxyWxz': 4, 'DxyW': 16, 'DxzW': 16, 'DyzW': 8, 'D3': 16, 'RWyz': 2},
    ('xy xz', 'xyz'): {'WxyWxz': 8, 'DxyW': 32, 'DxzW': 32, 'DyzW': 16, 'D3': 40},
    ('xy xz yz', ''): {'DxyW': 4, 'DxzW': 4, 'DyzW': 4, 'D3': 88, 'R': 4, 'RWxy': 2, 'RWxz': 2, 'RWyz': 2},
    ('xy xz yz', 'x'): {'DxyW': 20, 'DxzW': 20, 'DyzW': 16, 'D3': 112, 'R': 2, 'RWxy': 4, 'RWxz': 4},
    ('xy xz yz', 'xy'): {'DxyW': 48, 'DxzW': 36, 'DyzW': 36, 'D3': 224, 'RWxy': 10},
    ('xy xz yz', 'xyz'): {'DxyW': 96, 'DxzW': 96, 'DyzW': 96, 'D3': 488},
}


def r_value(a, b, c):
    return R[class_of(a, b, c)]


def section5(mutate):
    if mutate == 'table':
        ELIM[('xy xz', 'yz')]['D3'] = 17
    done, bad = set(), []
    for (rf, wf), d in ELIM.items():
        for s in itertools.permutations(range(3)):
            pr = [tuple(sorted((s['xyz'.index(p[0])], s['xyz'.index(p[1])]))) for p in rf.split()]
            wt = [s['xyz'.index(ch)] for ch in wf]
            key = (tuple(sorted(pr)), tuple(sorted(wt)))
            want = combo({rename(n, s): c for n, c in d.items()})
            got = []
            for t in REPS:
                tot = 0
                for h in RAYS:
                    x = 1
                    for i, j in pr:
                        x *= r_value(h, t[i], t[j])
                    for i in wt:
                        x *= W(h, t[i])
                    tot += x
                got.append(tot)
            if got != want or min(d.values()) < 0:
                bad.append(key)
            done.add(key)
    check('elimination table: 20 identities, all 64 cases by symmetry', len(done) == 64 and not bad, str(bad[:4]) if bad else '')
    # contraction h = x of an R factor: R(x,x,y) = 1 + W + 2D
    check('R(x,x,y) = 1 + W(x,y) + 2 D(x,y)', all(r_value(a, a, b) == 1 + W(a, b) + 2 * D(a, b) for a in RAYS for b in RAYS))


# ---------------------------------------------------------------- section 6: the cone as a list of inequalities, small pieces
def prim(v):
    g = 0
    for x in v:
        g = math.gcd(g, x)
    return tuple(x // g for x in v)


def extreme_rays(A):
    """primitive integer generators of the extreme rays of {y : a.y >= 0 for a in A}; A spans the space, the cone is pointed.
    Double description with the combinatorial adjacency test, exact integers."""
    n = len(A[0])
    base, M = [], []
    for i, a in enumerate(A):                      # a maximal independent subset of rows
        v = [Fr(x) for x in a]
        for piv, row in M:
            if v[piv] != 0:
                v = [x - v[piv] * y for x, y in zip(v, row)]
        p = next((j for j, x in enumerate(v) if x != 0), None)
        if p is not None:
            M.append((p, [x / v[p] for x in v]))
            base.append(i)
            if len(base) == n:
                break
    assert len(base) == n
    B = [[Fr(x) for x in A[i]] + [Fr(int(k == j)) for k in range(n)] for j, i in enumerate(base)]
    for c in range(n):
        p = next(i for i in range(c, n) if B[i][c] != 0)
        B[c], B[p] = B[p], B[c]
        B[c] = [x / B[c][c] for x in B[c]]
        for i in range(n):
            if i != c and B[i][c] != 0:
                q = B[i][c]
                B[i] = [x - q * y for x, y in zip(B[i], B[c])]
    rays = []
    for j in range(n):
        v = [B[i][n + j] for i in range(n)]
        d = 1
        for x in v:
            d = d * x.denominator // math.gcd(d, x.denominator)
        rays.append(prim([int(x * d) for x in v]))
    used = list(base)
    for i, a in enumerate(A):
        if i in base:
            continue
        val = {r: sum(x * y for x, y in zip(a, r)) for r in rays}
        zero = {r: frozenset(j for j in used if sum(x * y for x, y in zip(A[j], r)) == 0) for r in rays}
        new = []
        for p in rays:
            if val[p] <= 0:
                continue
            for q in rays:
                if val[q] >= 0:
                    continue
                common = zero[p] & zero[q]
                if len(common) < n - 2 or any(common <= zero[r] for r in rays if r != p and r != q):
                    continue
                new.append(prim([val[p] * y - val[q] * x for x, y in zip(p, q)]))
        rays = [r for r in rays if val[r] >= 0] + list(dict.fromkeys(new))
        used.append(i)
    return sorted(set(rays))


def facets():
    gens = [tuple(GEN[n]) for n in NAMES]
    F = extreme_rays(gens)
    back = extreme_rays(F)
    return F, back == sorted(prim(g) for g in gens)


def digest(rows):
    """fingerprint of a list of integer rows, for comparison with the second program"""
    return hashlib.sha256('\n'.join(' '.join(map(str, r)) for r in sorted(rows)).encode()).hexdigest()[:16]


def connected_labelled(m):
    """number of connected labelled graphs on m vertices"""
    c = [0, 1]
    for n in range(2, m + 1):
        c.append(2 ** (n * (n - 1) // 2) - sum(math.comb(n - 1, k - 1) * c[k] * 2 ** ((n - k) * (n - k - 1) // 2) for k in range(1, n)))
    return c[m]


def run_pieces(exe, m, rows, extra=()):
    """the counts in the summary line of the C program, and its exit status"""
    out = subprocess.run([exe, str(m), rows] + [str(x) for x in extra], capture_output=True, text=True)
    lines = [l for l in out.stdout.splitlines() if not l.startswith('RESULT: ')]
    done = bool(lines) and lines[-1].startswith('m=')
    for l in lines[:-1] if done else lines + ['no summary, exit status %d' % out.returncode]:
        print('       ' + l)
    counts = dict(kv.split('=') for kv in lines[-1].split()) if done else dict.fromkeys(('classes', 'labelled', 'pieces', 'negative', 'top'), '-1')
    return counts, out.returncode


def section6(mutate, seven):
    F, dual_ok = facets()
    check('the cone is given by 108 linear inequalities (double description, and back to the 19 generators)', len(F) == 108 and dual_ok, 'fingerprint ' + digest(F))
    named = [lin(O=1), XI] + BS
    for p in ('AB', 'AC', 'BC'):
        named += [lin(**{'H' + p: 1}), lin(**{'F' + p: 1, 'O': -1}), lin(**{'H' + p: -1, 'J': 1}), lin(**{'G' + p: 1, 'H' + p: 1, 'J': -2})]
    check('w_O, w_H, w_F - w_O, w_J - w_H, w_G + w_H - 2 w_J, B and Xi are among the 108', all(tuple(map(int, f)) in F for f in named))
    if mutate == 'row':
        i = next(k for k, v in enumerate(F) if v == tuple(XI))
        F[i] = tuple(x - (k == 4) for k, x in enumerate(F[i]))     # drop w_O from the row Xi
    with tempfile.TemporaryDirectory() as tmp:
        exe, rows = os.path.join(tmp, 'pieces'), os.path.join(tmp, 'rows.txt')
        cc = os.environ.get('CC', 'cc')
        subprocess.run([cc, '-O2', '-o', exe, os.path.join(HERE, 'radial-cone-lower-end-gluing-pieces.c')], check=True)
        with open(rows, 'w') as f:
            f.write('%d\n' % len(F) + '\n'.join(' '.join(map(str, v)) for v in F) + '\n')
        graphs = [None, 1, 1, 2, 6, 21, 112, 853]
        if seven:
            k, n = map(int, seven.split('/'))
            r, code = run_pieces(exe, 7, rows, (853 * (k - 1) // n, 853 * k // n))
            check('seven hidden vertices, part %d of %d: graphs %d to %d of 853' % (k, n, 853 * (k - 1) // n + 1, 853 * k // n),
                  code == 0 and int(r['classes']) == 853 and int(r['labelled']) == connected_labelled(7) and int(r['negative']) == 0,
                  '%s pieces visited, %s negative values' % (r['pieces'], r['negative']))
            return
        for m in range(1, 7):
            r, code = run_pieces(exe, m, rows)
            check('connected pieces, hidden vertices: %d; all 108 inequalities hold' % m,
                  code == 0 and int(r['classes']) == graphs[m] and int(r['labelled']) == connected_labelled(m) and int(r['negative']) == 0,
                  '%s graphs, %s pieces visited, %s negative values, largest weight %s' % (r['classes'], r['pieces'], r['negative'], r['top']))


def main():
    a = sys.argv[1:]
    mutate = a[a.index('--mutate') + 1] if '--mutate' in a else None
    seven = a[a.index('--seven') + 1] if '--seven' in a else None
    if mutate not in (None, 'row', 'table', 'product', 'star'):
        sys.exit('unknown mutation ' + mutate)
    if '--list' in a:
        for f in facets()[0]:
            print(' '.join('%+d*w_%s' % (x, c) for x, c in zip(f, CLASSES) if x) + ' >= 0')
        return
    if mutate:
        print('deliberately broken input: ' + mutate)
    if not seven:
        section1()
        section2()
        section4(mutate)
        section5(mutate)
    section6(mutate, seven)
    if FAILED:
        print('failed checks: %d' % len(FAILED))
    print('RESULT: ' + ('FAILED' if FAILED else 'as stated'))
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
