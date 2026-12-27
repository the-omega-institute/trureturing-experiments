"""Exact checks for orthogonal-clock-fits.md: remaining retained sets, integer lifts and dual weights.

Run:  python3 experiments/quantum-geometry/ch38-s18-notes/orthogonal-clock-fits.py
The row counts that need no further step are in orthogonal-clock-rows.cpp.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import atan, pi, sin

from notes_common import check, finish

NORMALS = [n for n in product((-1, 0, 1), repeat=3) if n > (0, 0, 0)]
ROLE = [[bin(r & l).count("1") % 2 for l in range(8)] for r in range(8)]
B = [ROLE[h >> 3][h & 7] for h in range(64)]          # address h = l + 8 r
EPS = 320                                             # larger than |n.d| <= 39 for the displacements d below


def det_rows(a, b, c):
    bc = (b[1]*c[2] - b[2]*c[1], b[2]*c[0] - b[0]*c[2], b[0]*c[1] - b[1]*c[0])
    ca = (c[1]*a[2] - c[2]*a[1], c[2]*a[0] - c[0]*a[2], c[0]*a[1] - c[1]*a[0])
    ab = (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])
    return sum(x*y for x, y in zip(a, bc)), bc, ca, ab


def generic_points():
    found = {}
    for d in sorted(product(range(-13, 14), repeat=3), key=lambda v: sum(x*x for x in v)):
        s = tuple(sum(x*y for x, y in zip(n, d)) for n in NORMALS)
        if 0 not in s:
            found.setdefault(tuple(x > 0 for x in s), d)
        if len(found) == 96:
            return list(found.values())


GENERIC = generic_points()
KNOWN = {}


def directions(active):
    if active not in KNOWN:
        seen = {}
        for d in GENERIC:
            seen.setdefault(tuple(sum(x*y for x, y in zip(NORMALS[i], d)) > 0 for i in active), d)
        KNOWN[active] = list(seen.values())
    return KNOWN[active]


def cells(one, w, circle):
    """Points in all cells of the slope space with sorted vertices; window w/one, role step 1 or, on the circle, 1/2."""
    step = one//2 if circle else one
    levels = {w, -w, step + w, step - w, -step + w, -step - w}
    if circle:
        levels = {c % one for c in levels}
        planes = {c + k*one for c in levels for k in range(-2, 3)}
    else:
        planes = levels
    vertices = set()
    for a, b, c in combinations(NORMALS, 3):
        det, bc, ca, ab = det_rows(a, b, c)
        if det:
            for x, y, z in product(planes, repeat=3):
                p = tuple(12//det*(x*i + y*j + z*k) for i, j, k in zip(bc, ca, ab))
                if p[0] <= p[1] <= p[2] and (not circle or 0 <= p[0] and p[2] < 12*one):
                    vertices.add(p)
    for p in vertices:
        active = []
        for i, n in enumerate(NORMALS):
            t = sum(x*y for x, y in zip(n, p))
            if t % 12 == 0 and (t//12 % one if circle else t//12) in levels:
                active.append(i)
        for d in directions(tuple(active)):
            yield tuple(x*EPS + y for x, y in zip(p, d))


def windows(u, one, w, circle):
    """For each row the point sets inside one open window that starts at one of the points."""
    turn, size = 12*one*EPS, 12*w*EPS
    unit = turn//2 if circle else turn
    shift = [sum(u[i] for i in range(3) if l >> i & 1) for l in range(8)]
    for r in range(8):
        z = [ROLE[r][l]*unit - shift[l] for l in range(8)]
        if circle:
            yield {sum(1 << l for l, x in enumerate(z) if (x - a) % turn < size) for a in z}
        else:
            yield {sum(1 << l for l, x in enumerate(z) if 0 <= x - a < size) for a in z}


ONES = [bin(x).count("1") for x in range(256)]


def candidates(one, w, need, circle):
    """All sets of `need` addresses whose rows fit into windows for one u and whose columns fit for one v."""
    raw, best = set(), 0
    for u in cells(one, w, circle):
        rows, total = [], 0
        for r, wins in enumerate(windows(u, one, w, circle)):
            most = max(ONES[x] for x in wins)
            total += most
            if total + 8*(7 - r) < need:
                break
            rows.append((most, wins))
        else:
            best = max(best, total)
            slack = total - need
            if slack < 0:
                continue
            part, later = {(0, 0)}, total
            for r, (most, wins) in enumerate(rows):
                later -= most
                sub = {x & keep for x in wins for keep in range(256) if ONES[x & keep] >= most - slack} if slack else \
                    {x for x in wins if ONES[x] == most}
                part = {(n + ONES[x], m | x << 8*r) for n, m in part for x in sub
                        if need - later <= n + ONES[x] <= need}
            raw |= {m for n, m in part if n == need}
    family = set()
    for p in permutations(range(3)):
        move = [sum((x >> i & 1) << p[i] for i in range(3)) for x in range(8)]
        table = [sum(1 << move[x] for x in range(8) if b >> x & 1) for b in range(256)]
        for m in raw:
            rows = [table[m >> 8*r & 255] for r in range(8)]
            # at d = 1/2 the translation of r by f changes the roles by l.f, which u absorbs
            for f in range(8) if circle else (0,):
                family.add(sum(rows[r] << 8*(move[r] ^ f) for r in range(8)))
    column = [[sum(1 << 8*x + r for x in range(8) if b >> x & 1) for b in range(256)] for r in range(8)]
    return best, {m for m in family if sum(column[r][m >> 8*r & 255] for r in range(8)) in family}


SYMMETRY = []                                         # permutations of the three places and exchanges l_i <-> r_i
for p in permutations(range(3)):
    for f in range(8):
        image = []
        for h in range(64):
            v = 0
            for i in range(3):
                x, y = h >> i & 1, h >> i + 3 & 1
                if f >> i & 1:
                    x, y = y, x
                v |= x << p[i] | y << p[i] + 3
            image.append(v)
        SYMMETRY.append(image)


def orbits(masks):
    masks, reps = set(masks), []
    while masks:
        m = min(masks)
        reps.append(m)
        masks -= {sum(1 << g[h] for h in range(64) if m >> h & 1) for g in SYMMETRY}
    return reps


def dual_weights(points, ends):
    """Weights c with sum c = 0, sum c h = 0, sum |c| = 1 and sum c y >= t for every (y, t) in ends, or None.

    Exact two phase simplex method with Bland's rule; the caller checks the answer independently.
    """
    k, rows = len(points), 8 + len(ends)
    columns = []                                      # positive parts of c, negative parts of c, slacks of the inequalities
    for sign in (1, -1):
        for j, h in enumerate(points):
            columns.append([sign] + [sign*(h >> i & 1) for i in range(6)] + [1] + [sign*y[j] - t for y, t in ends])
    columns += [[-int(i == e) for i in range(rows)] for e in range(8, rows)]
    table = [[F(c[i]) for c in columns] + [F(int(i == 7))] for i in range(rows)]
    width = len(columns)
    basis = [width + 1 + i for i in range(rows)]
    cost = [-sum(table[i][j] for i in range(rows)) for j in range(width + 1)]
    while True:
        enter = next((j for j in range(width) if cost[j] < 0), None)
        if enter is None:
            break
        ratios = [(table[i][-1]/table[i][enter], basis[i], i) for i in range(rows) if table[i][enter] > 0]
        i = min(ratios)[2]
        pivot = table[i][enter]
        table[i] = [x/pivot for x in table[i]]
        for other in range(rows):
            if other != i and table[other][enter]:
                f = table[other][enter]
                table[other] = [x - f*y for x, y in zip(table[other], table[i])]
        f = cost[enter]
        cost = [x - f*y for x, y in zip(cost, table[i])]
        basis[i] = enter
    if cost[-1]:
        return None
    c = [F(0)]*k
    for i, j in enumerate(basis):
        if j < 2*k:
            c[j % k] += table[i][-1]*(1 if j < k else -1)
    return c


def certified(points, ends):
    c = dual_weights(points, ends)
    if c is None or not any(c) or sum(c) or any(sum(x for x, h in zip(c, points) if h >> i & 1) for i in range(6)):
        return False
    size = sum(map(abs, c))
    return all(sum(x*v for x, v in zip(c, y)) >= t*size for y, t in ends)


# --- section 1: the angle ---------------------------------------------------------------------------------------------
t2 = sin(pi/8)
d0 = 2*abs(atan((1 - t2)/(1 + t2)) - atan(t2))/pi
check("d = %.11f lies in (0, 1/14)" % d0, abs(d0 - .03464398951) < 1e-11 and d0 < 1/14)

# --- section 2: the line ------------------------------------------------------------------------------------------------
FITS = {16: ((1, 2, 4), 8, F(-7, 16), F(7, 16)), 17: ((1, 2, 3), 7, F(-3, 7), F(3, 7)),
        18: ((-1, 2, 2), 6, F(-1, 4), F(5, 12)), 19: ((1, 1, 2), 5, F(-2, 5), F(2, 5)),
        20: ((-1, 1, 1), 3, F(0), F(1, 3)), 22: ((-1, 1, 1), 2, F(-1, 4), F(1, 4))}
for q, (slope, size, start, error) in FITS.items():
    fit = [start + sum(F(slope[i], size)*((h >> i & 1) + (h >> i + 3 & 1)) for i in range(3)) for h in range(64)]
    good = sum(abs(b - x) <= error for b, x in zip(B, fit))
    check("line, q = %d: the stated fit has error %s on %d addresses" % (q, error, good), good >= 64 - q)
for q, rho in ((17, F(3, 7)), (18, F(5, 12)), (19, F(2, 5)), (21, F(1, 3))):
    w = 2*rho
    best, left = candidates(w.denominator, w.numerator, 64 - q, False)
    ok = True
    for m in orbits(left):
        points = [h for h in range(64) if m >> h & 1]
        ok = ok and certified(points, [([B[h] for h in points], rho)])
    check("line, q = %d: row sums up to %d, %d sets fit rows and columns, none has error below %s"
          % (q, best, len(left), rho), ok)

# --- section 3: the circle ------------------------------------------------------------------------------------------------


def circle_error(h, start, slopes, d):
    x = (start + sum(s for i, s in enumerate(slopes) if h >> i & 1) - d*B[h]) % 1
    return min(x, 1 - x)


for q, start, slopes, e in ((14, F(25, 32), (F(3, 16), F(3, 16), F(1, 4)), F(7, 32)), (15, F(4, 5), (F(1, 5),)*3, F(1, 5)),
                            (16, F(5, 8), (F(1, 4),)*3, F(1, 8))):
    errors = [circle_error(h, start, slopes*2, F(1, 2)) for h in range(64)]
    check("circle, d = 1/2, q = %d: the stated fit has error %s on %d addresses" % (q, e, sum(x <= e for x in errors)),
          sum(x <= e for x in errors) >= 64 - q)
check("addresses 000|000 and 001|001 have predictions 25/32 and 9/32 and residuals -7/32",
      F(25, 32) - 1 == F(-7, 32) and (F(25, 32) + 2*F(1, 4)) % 1 == F(9, 32) and F(9, 32) - F(1, 2) == F(-7, 32) and B[36] == 1)
for q, fit, error in ((14, lambda d: ((9 - 3*d)/16, ((5 + d)/8, (5 + d)/8, (1 + d)/2)), lambda d: (1 + 5*d)/16),
                      (15, lambda d: ((7 - 6*d)/10, ((3 + d)/5, (3 + d)/5, (2 + 4*d)/5)), lambda d: (1 + 2*d)/10)):
    kept = []
    for h in range(64):
        lifts = []
        for d in (F(1, 3), F(1, 2)):
            start, slopes = fit(d)
            x = start + sum(s for i, s in enumerate(slopes*2) if h >> i & 1) - d*B[h]
            lifts.append(round(x) if abs(x - round(x)) <= error(d) else None)
        if lifts[0] == lifts[1] is not None:
            kept.append(h)
    check("circle, q = %d: the fit linear in d keeps %d addresses with the same lifts at d = 1/3 and 1/2" % (q, len(kept)),
          len(kept) >= 64 - q)

best, at_right = candidates(32, 14, 50, True)
first = min(at_right)
shifted = {sum(1 << (h ^ f) for h in range(64) if first >> h & 1) for f in range(64)}
full = {sum(1 << g[h] for h in range(64) if m >> h & 1) for m in shifted for g in SYMMETRY}
check("circle, d = 1/2, window 7/16: row sums up to %d, %d sets fit rows and columns, one orbit with translations"
      % (best, len(at_right)), best == 50 and len(at_right) == 96 and full == at_right)
best, left = candidates(4, 2, 50, True)
reps = orbits(left)
check("circle, d = 1/2, window 1/2: %d sets of 50 addresses, %d orbits" % (len(left), len(reps)),
      len(left) == 672 and len(reps) == 60 and at_right <= left)

# all integer lifts of the 60 sets
TURN = 12*4*EPS
ALL = []
for u in cells(4, 2, True):
    for v in set(permutations(u)):
        rows = []
        for r in range(8):
            z = [ROLE[r][l]*(TURN//2) - sum(v[i] for i in range(3) if l >> i & 1) for l in range(8)]
            found = set()
            for a in z:
                found.add(tuple((x - a)//TURN if (x - a) % TURN < TURN//2 else None for x in z))
            rows.append(found)
        ALL.append(rows)


def row_lifts(rows):
    """All integer patterns n, normalised to minimum 0 in each row, for the given eight point sets."""
    out = set()
    for cell in ALL:
        options = []
        for need, found in zip(rows, cell):
            fits = set()
            for f in found:
                if all(f[l] is not None for l in range(8) if need >> l & 1):
                    low = min((f[l] for l in range(8) if need >> l & 1), default=0)
                    fits.add(tuple(f[l] - low if need >> l & 1 else None for l in range(8)))
            if not fits:
                break
            options.append(fits)
        else:
            out |= set(product(*options))
    return out


def glue(m, a, c):
    """The pattern n(h) = a[r][l] + x[r] = c[l][r] + y[l] on the set m, or None if a and c contradict each other."""
    x, y, todo = {0: 0}, {}, [(True, 0)]
    while todo:
        is_row, i = todo.pop()
        for j in range(8):
            r, l = (i, j) if is_row else (j, i)
            if m >> 8*r + l & 1:
                v = a[r][l] + x[r] - c[l][r] if is_row else c[l][r] + y[l] - a[r][l]
                target, key = (y, l) if is_row else (x, r)
                if key not in target:
                    target[key] = v
                    todo.append((not is_row, key))
                elif target[key] != v:
                    return None
    assert len(x) == len(y) == 8
    return [a[h >> 3][h & 7] + x[h >> 3] if m >> h & 1 else None for h in range(64)]


def reduce(points, n):
    """Subtract the affine function that agrees with n on seven affinely independent points."""
    solved = []
    for h in points:
        v = [F(1)] + [F(h >> i & 1) for i in range(6)] + [F(n[h])]
        for p, row in solved:
            v = [x - v[p]*y for x, y in zip(v, row)]
        p = next((i for i in range(7) if v[i]), None)
        if p is not None:
            v = [x/v[p] for x in v]
            solved = [(q, [x - row[p]*y for x, y in zip(row, v)]) for q, row in solved] + [(p, v)]
    c = dict((p, row[7]) for p, row in solved)
    assert len(c) == 7
    return tuple(n[h] - c[0] - sum(c[i + 1] for i in range(6) if h >> i & 1) for h in points)


ok, count = True, []
for m in reps:
    rows = [m >> 8*r & 255 for r in range(8)]
    cols = [sum((m >> 8*r + l & 1) << r for r in range(8)) for l in range(8)]
    points = [h for h in range(64) if m >> h & 1]
    patterns = set()
    across = row_lifts(cols)
    for a in row_lifts(rows):
        for c in across:
            n = glue(m, a, c)
            if n:
                patterns.add(reduce(points, n))
    count.append(len(patterns))
    for n in patterns:
        ends = [([d*B[h] - x for h, x in zip(points, n)], (1 + 5*d)/16) for d in (F(1, 3), F(1, 2))]
        ok = ok and certified(points, ends)
check("circle, q = 14: %d orbits with %d integer lifts, none allows an error below (1 + 5d)/16 for 1/3 <= d <= 1/2"
      % (len(reps), sum(count)), ok and min(count) > 0)
finish()
