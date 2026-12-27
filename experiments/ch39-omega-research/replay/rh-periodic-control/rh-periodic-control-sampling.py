"""Numerical side evidence for the periodic control frontier.  Floating point: evidence, not a proof.

Setting.  x, y >= 0 are 1-Lipschitz and periodic, P' = x - y, P stays in a strip of width one; e = mean(x^2 - y^2) and
mu = mean(x).  The text gives the least mass rate M(e) in closed form,
    e = c(c^2 - 3c + 4)/(3 - c),   M = 4c(2-c)^2/[3(3-c)(1-c)],
with the support line e - lambda mu <= c^2, lambda = 3(1-c)^2/[2(2-c)].

What is computed, without using the proof:
 A. The shared-height cycle is sampled on a uniform time grid and integrated numerically; the rates are compared with the
    closed form for several c.
 B. Random profiles x are paired with the y that minimises the integral of y^2 inside the strip (a taut string).  This y has
    to be nonnegative and 1-Lipschitz again.  A random local search then tries to push the mass rate below M(e).
 C. The best cycle mean of e - lambda mu on a lattice of controls, by value iteration, for c that are not lattice values.  No
    shape is assumed; the values have to approach c^2 from below when the lattice is refined.
 D. The superlevel truncation of (x - c)_+ on random profiles: the three inequalities behind the lower end 16.41229.

Requires: Python 3 and numpy.
No files, no network, no subprocess.  Fixed random seeds.  Last line: RESULT.  Exit status 0 only if every check passes."""
import random
import sys

import numpy as np

FAILS = []


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    sys.stdout.flush()
    if not ok:
        FAILS.append(name)


def control(name, test, good, bad):
    """`test` has to hold for the stated data and has to fail for the altered data, so no control is empty."""
    fine = bool(test(*good)) and not bool(test(*bad))
    print(('  ok    ' if fine else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    sys.stdout.flush()
    if not fine:
        FAILS.append('control: ' + name)


def gain_of(c):
    return c * (c * c - 3 * c + 4) / (3 - c)


def mass_of(c):
    return 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))


def frontier(e):
    lo, hi = 0.0, 1.0
    for _ in range(70):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if gain_of(mid) < e else (lo, mid)
    return mass_of((lo + hi) / 2)


# ---------------------------------------------------------------------------------------------- A
print('A. Shared-height cycle on a uniform time grid')


def shared_profile(c, n):
    """values of x and y at n + 1 equally spaced times over one period"""
    b = (1 / 3 + c * c + 2 * c - 2 * c ** 3 / 3) / (1 - c * c)
    T = 2 * (b + 1) + 1 / c - c
    times = np.linspace(0, T, n + 1)
    knots = np.cumsum([0, b - c, 1, 1, b - c, c, 1 / c - c, c])
    x = np.interp(times, knots, [c, b, b + 1, b, c, 0, 0, c])
    y = np.interp(times, knots, [c, b, b, b, c, c, c, c])
    return times, x, y


def quadrature_agrees(shift, n=200000):
    """numerical rates against the closed form; `shift` alters the constant 4 of the gain rate"""
    worst = quadrature_agrees.worst = 0.0
    for c in (0.02, 0.05, 0.09465031532071563963, 0.2, 0.35, 0.5, 0.7, 0.9):
        t, x, y = shared_profile(c, n)
        dt = np.diff(t)
        P = np.concatenate([[0], np.cumsum((x[1:] - y[1:] + x[:-1] - y[:-1]) / 2 * dt)])
        e = float(np.sum(((x[1:] ** 2 - y[1:] ** 2) + (x[:-1] ** 2 - y[:-1] ** 2)) / 2 * dt) / t[-1])
        mu = float(np.sum((x[1:] + x[:-1]) / 2 * dt) / t[-1])
        slope = max(float(np.max(np.abs(np.diff(x) / dt))), float(np.max(np.abs(np.diff(y) / dt))))
        if P.max() - P.min() > 1 + 1e-6 or abs(P[-1]) > 1e-6 or slope > 1 + 1e-6:
            return False
        e_closed = c * (c * c - 3 * c + 4 + shift) / (3 - c)
        worst = max(worst, abs(e / e_closed - 1), abs(mu / mass_of(c) - 1))
    quadrature_agrees.worst = worst
    return worst < 1e-6


check('gain and mass rates for eight values of c', quadrature_agrees(0.0), 'largest relative deviation %.1e' % quadrature_agrees.worst)
control('closed form of the gain rate with 4.001 in place of 4', quadrature_agrees, (0.0,), (0.001,))

# ---------------------------------------------------------------------------------------------- B
print('B. Random profiles with the best second deficit')


def taut(x, dt, width=1.0, reps=5):
    """x at n nodes of one period; returns the cell slopes of the taut string between X - width and X (middle period)"""
    n = len(x)
    X = [0.0]
    for _ in range(reps):
        for i in range(n):
            X.append(X[-1] + (x[i] + x[(i + 1) % n]) / 2 * dt)
    N = len(X) - 1
    low, up = [v - width for v in X], X[:]
    low[0] = up[0] = X[0] - width / 2
    low[N] = up[N] = X[N] - width / 2
    out = [0.0] * N
    i0, s0 = 0, low[0]
    while i0 < N:
        smin, smax, kmin, kmax, turn = -1e18, 1e18, i0, i0, 0
        for i in range(i0 + 1, N + 1):
            a, b = (low[i] - s0) / (i - i0), (up[i] - s0) / (i - i0)
            if a > smax:
                turn = 1
                break
            if b < smin:
                turn = -1
                break
            if a >= smin:
                smin, kmin = a, i
            if b <= smax:
                smax, kmax = b, i
        if turn == 0:
            k, value = N, low[N]
        elif turn == 1:
            k, value = kmax, up[kmax]
        else:
            k, value = kmin, low[kmin]
        slope = (value - s0) / (k - i0) / dt
        for j in range(i0, k):
            out[j] = slope
        i0, s0 = k, value
    m = (reps // 2) * n
    return out[m:m + n]


def rates(x, dt, width=1.0):
    n = len(x)
    y = taut(x, dt, width)
    gx = sum(x[i] ** 2 + x[i] * x[(i + 1) % n] + x[(i + 1) % n] ** 2 for i in range(n)) / (3 * n)
    return gx - sum(v * v for v in y) / n, sum(x) / n


def lipschitz(x, dt):
    """largest 1-Lipschitz periodic function below max(x, 0)"""
    x = [max(v, 0.0) for v in x]
    n = len(x)
    for _ in range(2):
        for i in range(2 * n):
            x[(i + 1) % n] = min(x[(i + 1) % n], x[i % n] + dt)
        for i in range(2 * n, 0, -1):
            x[(i - 1) % n] = min(x[(i - 1) % n], x[i % n] + dt)
    return x


def random_profile(rng, n):
    T = rng.uniform(3, 22)
    dt = T / n
    x = [0.0] * n
    for _ in range(rng.randint(1, 5)):
        centre, height, flat = rng.uniform(0, T), rng.uniform(0.2, 2.5), rng.choice([0.0, rng.uniform(0, 2)])
        for i in range(n):
            gap = abs((i * dt - centre + T / 2) % T - T / 2)
            x[i] = max(x[i], height - max(0.0, gap - flat))
    if rng.random() < 0.5:
        x = [v + rng.uniform(-0.2, 0.2) for v in x]
    return lipschitz(x, dt), dt


def refined(x, dt, width, parts=12):
    """mu/M(e) of the same piecewise linear x on a grid `parts` times finer: P then overshoots the strip by dt^2/4 at most"""
    n = len(x)
    fine_x = [x[i] + (x[(i + 1) % n] - x[i]) * r / parts for i in range(n) for r in range(parts)]
    e, mu = rates(fine_x, dt / parts, width)
    return mu / frontier(e)


def smallest_ratio(width, samples=160, moves=900):
    """least value of mu/M(e) over random profiles and over a random local search that starts from the best ones"""
    rng = random.Random(20240611)
    found = []
    for _ in range(samples):
        x, dt = random_profile(rng, rng.choice([120, 160, 200]))
        e, mu = rates(x, dt, width)
        if 0.004 < e < 0.999:
            found.append((mu / frontier(e), dt, x))
    found.sort(key=lambda r: r[0])
    first = min(refined(x, dt, width) for _, dt, x in found[:40])
    best = []
    for ratio, dt, x in found[:3]:
        for step in range(moves):
            n = len(x)
            new, scale = x[:], rng.choice([0.02, 0.05, 0.15, 0.4])
            centre, size, flat = rng.randrange(n), rng.uniform(-scale, scale), rng.randrange(n // 3)
            for i in range(n):
                gap = abs((i - centre + n // 2) % n - n // 2)
                new[i] += size * max(0.0, 1 - max(0, gap - flat) * dt / 0.5)
            new_dt = dt * rng.uniform(0.97, 1.03) if rng.random() < 0.3 else dt
            new = lipschitz(new, new_dt)
            e, mu = rates(new, new_dt, width)
            if 0.004 < e < 0.999 and mu / frontier(e) < ratio:
                ratio, x, dt = mu / frontier(e), new, new_dt
        best.append(refined(x, dt, width))
    smallest_ratio.report = first, best, len(found)
    return min(best)


def best_y_is_admissible(stretch, samples=120):
    """the taut-string y is nonnegative and 1-Lipschitz for 1-Lipschitz x >= 0; `stretch` multiplies x"""
    rng = random.Random(5)
    contacts = best_y_is_admissible.contacts = 0
    for _ in range(samples):
        x, dt = random_profile(rng, 240)
        x = [stretch * v for v in x]
        y = taut(x, dt)
        jumps = [abs(y[i] - y[i - 1]) for i in range(1, len(y))]
        contacts += sum(j > 1e-12 for j in jumps)
        if min(y) < -1e-12 or max(jumps) > dt * (1 + 1e-9):
            return False
    best_y_is_admissible.contacts = contacts
    return True


def not_below(width):
    """the search runs on a coarse grid; its results are judged on the finer grid, with tolerance 10^-4"""
    return smallest_ratio(width) >= 1 - 1e-4


check('the best second deficit is nonnegative and 1-Lipschitz on 120 random profiles', best_y_is_admissible(1.0),
      '%d grid steps on which it varies' % best_y_is_admissible.contacts)
control('profiles x of slope up to 2', best_y_is_admissible, (1.0,), (2.0,))
good = not_below(1.0)
first, best, count = smallest_ratio.report
check('no profile falls below the frontier', good,
      '%d random profiles: least mu/M(e) = %.4f; after the local search %s' % (count, first, ', '.join('%.6f' % v for v in best)))


def shared_cycle_ratio(width):
    t, x, _ = shared_profile(0.09465031532071563963, 1500)
    e, mu = rates(list(x[:-1]), t[1] - t[0], width)
    return mu / frontier(e)


base = shared_cycle_ratio(1.0)
check('the shared-height x with the computed best y reproduces the frontier', abs(base - 1) < 1e-4, 'mu/M(e) = %.7f' % base)
control('a strip of width 1.05 in place of 1', lambda w: shared_cycle_ratio(w) >= 1 - 1e-4, (1.0,), (1.05,))

# ---------------------------------------------------------------------------------------------- C
print('C. Best cycle mean on a lattice, no shape assumed')


def lattice_value(c, k, box, burn, run):
    """growth rate of the optimal total reward: a lower estimate of the support value at lambda(c)"""
    lam = 3 * (1 - c) ** 2 / (2 * (2 - c))
    H, W = int(round(box * k)), 2 * k * k
    h = np.arange(H + 1)
    a, b = h[:, None, None], h[None, :, None]
    p = np.arange(W + 1)[None, None, :]
    plan = []
    for da in (-1, 0, 1):
        for db in (-1, 0, 1):
            dp = 2 * (a - b) + da - db
            ok = (a + da >= 0) & (a + da <= H) & (b + db >= 0) & (b + db <= H) & (p + dp >= 0) & (p + dp <= W)
            src = np.nonzero(ok.ravel())[0]
            dst = np.broadcast_to(((a + da) * (H + 1) + b + db) * (W + 1) + p + dp, ok.shape)[ok]
            u0, u1, v0, v1 = a / k, (a + da) / k, b / k, (b + db) / k
            w = ((u0 * u0 + u0 * u1 + u1 * u1) - (v0 * v0 + v0 * v1 + v1 * v1)) / 3 - lam * (u0 + u1) / 2
            plan.append((src, dst, np.broadcast_to(w, ok.shape)[ok]))
    V = np.zeros((H + 1) * (H + 1) * (W + 1))
    mark = None
    for sweep in range(burn + run):
        if sweep == burn:
            mark = float(V.max())
        new = np.full_like(V, -1e18)
        for src, dst, w in plan:
            new[src] = np.maximum(new[src], w + V[dst])
        V = new
    return (float(V.max()) - mark) / run


fine = True
for c, box in ((0.0946503153, 1.8), (0.27, 2.2), (0.42, 2.8), (0.6, 4.2)):
    vals = [lattice_value(c, k, box, 1200, 2400) for k in (3, 5, 7)]
    gaps = [c * c - v for v in vals]
    fine = fine and all(g > -2e-4 for g in gaps) and gaps[-1] < 0.12 * c * c + 1e-3
    print('    c = %.4f: c^2 = %.6f, lattice values for tau = 1/3, 1/5, 1/7: %s' % (c, c * c, ', '.join('%.6f' % v for v in vals)))
check('all lattice values are at most c^2 (up to the averaging error 2e-4) and the finest ones are close to it', fine)

# ---------------------------------------------------------------------------------------------- D
print('D. Superlevel truncation on random profiles')


def area(seg, level):
    tot = 0.0
    for (t0, s0), (t1, s1) in zip(seg, seg[1:]):
        a0, a1, t = s0 - level, s1 - level, t1 - t0
        if a0 >= 0 and a1 >= 0:
            tot += t * (a0 + a1) / 2
        elif a0 > 0 or a1 > 0:
            tot += t * max(a0, a1) ** 2 / (2 * abs(a1 - a0))
    return tot


def split(seg, level):
    out, cur = [], []
    for (t0, s0), (t1, s1) in zip(seg, seg[1:]):
        if s0 > level and s1 > level:
            cur.append((t1, s1))
        elif s0 > level or s1 > level:
            cross = t0 + (level - s0) * (t1 - t0) / (s1 - s0)
            if s1 > level:
                cur = [(cross, level), (t1, s1)]
            else:
                out.append(cur + [(cross, level)])
                cur = []
    return out


def truncated(seg, level, limit):
    """(level measure of the retained branches, removed area) of one branch that starts and ends at `level`"""
    whole = area(seg, level)
    if whole < limit:
        return 0.0, whole
    top = max(s for _, s in seg)
    lo, hi = level, top                                             # largest level at which one retained branch remains
    for _ in range(60):
        mid = (lo + hi) / 2
        parts = [p for p in split(seg, mid) if len(p) > 1]
        if len(parts) == 1 and area(parts[0], mid) >= limit:
            lo = mid
        else:
            hi = mid
    parts = split(seg, hi)
    if len(parts) > 1:
        rec = [truncated(p, hi, limit) for p in parts]
        return hi - level + sum(r[0] for r in rec), sum(r[1] for r in rec)
    return lo - level, limit


def truncation_slack(factor, samples=250):
    """least slack of (I1), (I2), (I3) over random profiles; `factor` multiplies the term (2B/3)j of (I3)"""
    rng = random.Random(77)
    least = [9.0, 9.0, 9.0]
    for _ in range(samples):
        n = rng.choice([120, 180])
        x, dt = random_profile(rng, n)
        at = min(range(n), key=lambda i: x[i])
        x = [v - x[at] for v in x[at:] + x[:at]]                    # starts and ends at zero
        e, mu = rates(x, dt)
        root, clip = rng.uniform(0.4, 1.5), rng.uniform(0.02, 0.6)
        nodes = [(i * dt, x[i % n]) for i in range(n + 1)]
        T = n * dt
        rec = [truncated(p, clip, root * root) for p in split(nodes, clip)]
        d, j = sum(r[0] for r in rec) / T, sum(r[1] for r in rec) / T
        k = area([(t, clip - s) for t, s in nodes], 0.0) / T
        square = root * root * d * d / j if j > 0 else 0.0
        least = [min(least[0], mu - (j + 2 * root * d + square + clip - k)), min(least[1], clip * (1 - 2 * j / root - 2 * d) - k),
                 min(least[2], factor * 2 * root / 3 * j + 2 * d + clip * k - (j - k) ** 2 - e)]
    truncation_slack.least = least
    return min(least) > -2e-3


check('(I1), (I2), (I3) on 250 random profiles with random B and c', truncation_slack(1.0),
      'least slacks %.1e, %.1e, %.1e' % tuple(truncation_slack.least))
control('(I3) with B/6 in place of 2B/3', truncation_slack, (1.0,), (0.25,))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
