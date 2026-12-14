"""R524 signed adjoint and R525 predecessor cuts on the outward grid."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

SOURCES = Path(__file__).resolve().parent.parent
numbers = run_path(str(SOURCES / "ch39-folded-pell-global-tail/interval_guide.py"))
I, GRID, ZERO, ONE = (numbers[k] for k in ("Box", "GRID", "ZERO", "ONE"))
assert GRID == 10**60
native = run_path(str(SOURCES / "ch39-folded-pell-native-language.py"))
follow = native["follow"]
T = Q(196, 25)
M = Q(137, 10000)

def sq(x):
    return x.sq()


def intersect(a, b):
    result = I(max(a.lo, b.lo), min(a.hi, b.hi))
    assert result.lo <= result.hi
    return result


def blend(p, a, d):
    values = [(1-pp)*a + pp*d for pp in (I(p.lo, p.lo), I(p.hi, p.hi))]
    return I(min(v.lo for v in values), max(v.hi for v in values))


def row_data(row, ratio, z, c, e):
    """Return R multiplier, z image, F_x, F_z (as columns), and d_z log multiplier."""
    k, t, h = z
    zero = k*0
    p = sq(ratio).probability()
    if row == "3":
        a, d, j, g = 1+zero, c, t, h
        a_t = d_t = d_h = zero
        sign, j_t, g_h = 1, 1+zero, 1+zero
        gain, gamma = c, zero
    else:
        sign = 1 if row == "1" else -1
        u, v = 1+e*t, 1+sign*e*h
        a, d, j, g = (1-e)/u, v/u, (e+t)/u, (e+sign*h)/v
        a_t, d_t, d_h = -e*a/u, -e*d/u, sign*e/u
        j_t, g_h = (1-sq(e))/sq(u), sign*(1-sq(e))/sq(v)
        gain, gamma = v/(1-e), sign*e/v

    mass = 1-k
    a2, d2, g2 = sq(a), sq(d), sq(g)
    mix = blend(p, a2, d2)
    y, zz = mass*p*d2, mass*mix
    den = 1+zz
    s_next, t_next, h_next = 2*(1+zero)/den-1, (sq(j)+g2*y)/den, sign*j*g
    z_next = sq(s_next), t_next, h_next

    # Differentiate through p, k, t, h in this order.
    y_t, y_h = 2*mass*p*d*d_t, 2*mass*p*d*d_h
    dz_inputs = (mass*(d2-a2), -mix, 2*mass*(1-p)*a*a_t+y_t, y_h)
    dn_inputs = (g2*mass*d2, -g2*p*d2, 2*j*j_t+g2*y_t, 2*g*g_h*y+g2*y_h)
    dh_inputs = (zero, zero, sign*j_t*g, sign*j*g_h)
    columns = tuple((-4*s_next*dz/sq(den), (dn-t_next*dz)/den, dh)
                    for dz, dn, dh in zip(dz_inputs, dn_inputs, dh_inputs))
    fx = tuple(b*2*p*(1-p) for b in columns[0])
    return gain, z_next, fx, columns[1:], (zero, zero, gamma)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def adjoint(tables, z):
    """Gradient of log score in inlet (s^2,t,h), holding final x=log R fixed."""
    k, t, _ = z
    K = (ZERO,)*3
    g = (-ONE/(1-k), -2*ONE/(1+t), ZERO)
    for fx, cols, gamma in reversed(tables):
        denominator = 1-dot(K, fx)
        assert denominator.lo > 0
        K = tuple((dot(K, col)-part)/denominator
                  for col, part in zip(cols, gamma, strict=True))
        gf = dot(g, fx)
        g = tuple(dot(g, col)+gf*ki for col, ki in zip(cols, K, strict=True))
    return g


def native_pauli(word, c):
    """Independent normalized homogeneous Pauli recurrence at the seed."""
    x, a, b, z = map(I.make, native["SEED_COORDINATES"])
    for row in word:
        x, a, b, z = (v if row == axis else c*v
                      for v, axis in zip((x, a, b, z), "3123", strict=True))
        scalar = 1+2*sq(x)+sq(a)+sq(b)+sq(z)
        x, a, b, z = (2*x*(1+z)/scalar, 2*(a+b*z)/scalar,
                      2*(b+a*z)/scalar, 2*(z+sq(x)+a*b)/scalar)
    return (a+b)/(2*x), sq(2*x+a+b)


SWAP = str.maketrans("12", "21")
WINDOW = Q(801, 800), Q(100193, 100000)
BROAD = (I.make(0, Q(1, 16)), I.make(0, M), I.make(-M, M))
UNIT = 10**55


def as_bounds(value):
    return [Q(value.lo, GRID), Q(value.hi, GRID)]


def pair(value):
    return [value.lo, value.hi]


def scale(value):
    return (value * UNIT).__ceil__()


def gain(row, h, c, e):
    return c if row == "3" else (1 + (1 if row == "1" else -1) * e * h) / (1 - e)


def configure_grid(grid):
    """Choose the grid before constructing boxes for a signed replay."""
    global GRID, ONE, BROAD
    numbers["configure_grid"](grid)
    GRID, ONE = grid, I.make(1)
    BROAD = (I.make(0, Q(1, 16)), I.make(0, M), I.make(-M, M))


def matched_path(word, terminal, inlet, c, e, passes=5):
    """Enclose trajectories with the given terminal R and inlet state."""
    states = [inlet] + [BROAD] * len(word)
    for _ in range(passes):
        ratios = [None] * len(word) + [terminal]
        for j in reversed(range(len(word))):
            ratios[j] = ratios[j + 1] / gain(word[j], states[j][2], c, e)
        tables = []
        for j, row in enumerate(word):
            _, image, fx, cols, gamma = row_data(row, ratios[j], states[j], c, e)
            states[j+1] = tuple(intersect(a, b) for a, b in zip(image, states[j+1], strict=True))
            tables.append((fx, cols, gamma))
    return ratios, states, tables


def matched(word, terminal, inlet, c, e, passes=5):
    ratios, states, tables = matched_path(word, terminal, inlet, c, e, passes)
    return ratios[0], states[-1], tables


def gradient(word, terminal, inlet, c, e):
    ratio, state, tables = matched(word, terminal, inlet, c, e)
    return ratio, adjoint(tables, state)


def continuation_box(prefix, final, c, e):
    _, state, _ = matched(prefix, final, BROAD, c, e)
    return state


def ray_integral(word, terminal, endpoint, c, e, segments):
    """Integral of d(log H)/d(inlet state) along the ray to endpoint."""
    total = ZERO
    for j in range(segments):
        parameter = I.make(Q(j, segments), Q(j+1, segments))
        inlet = tuple(x * parameter for x in endpoint)
        _, derivatives = gradient(word, terminal, inlet, c, e)
        total += sum(d*x for d, x in zip(derivatives, endpoint, strict=True))
    return total / segments


def optimum_window(model, word, a, trial):
    # At a, compare the pure suffix guide and any whole pure guide ending
    # in word. The latter's optimizer lies in WINDOW, as does the suffix's.
    # At both ratios the #3781 local transfer error bounds their difference.
    # Strong log curvature then localizes the whole-guide optimizer.
    eps = model["local_error"](word, a)
    assert eps < T / 4
    lower, upper = trial["lower"], trial["upper"]
    assert lower > T / 2
    assert eps < lower / 2
    # At the competitor's optimizer U(x) >= U(x_trial)-2eps.
    # The rational expression below upper bounds log(U_max/U(x)).
    log_loss = (upper - lower + 2*eps) / (lower - 2*eps)
    max_log_distance_sq = Q(20, 3) * log_loss
    assert max_log_distance_sq < Q(1, 10**34)
    r_lo, r_hi = (Q(p, 10**80) for p in trial["ratio_e80"])
    # Trial-to-pure-optimum distance <= |f'|/(3/10).
    assert Q(trial["slope_abs_upper_e80"], 10**80) < Q(3, 10**19)
    # exp(1.1e-17) < 1 + 2e-17.
    pad = Q(2, 10**17)
    return I.make(max(WINDOW[0], r_lo / (1+pad)), min(WINDOW[1], r_hi*(1+pad)))
