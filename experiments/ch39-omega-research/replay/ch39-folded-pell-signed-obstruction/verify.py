"""Exact replay of the R525 forward-derivative audit for one native Pell word."""
from dataclasses import dataclass
from fractions import Fraction as F
import json
from pathlib import Path


GRID = 10**100
T = F(196, 25)
M = F(137, 10000)
ACCEPTING = {0, 2, 4, 10}


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    @classmethod
    def between(cls, lower, upper):
        lower = F(lower) * GRID
        upper = F(upper) * GRID
        return cls(lower.numerator // lower.denominator,
                   -(-upper.numerator // upper.denominator))

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls.between(value, value)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        other = self.coerce(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        products = tuple(a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Box(min(products) // GRID, -(-max(products) // GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        assert other.lo > 0
        quotients = tuple((a*GRID, b) for a in (self.lo, self.hi) for b in (other.lo, other.hi))
        return Box(min(a//b for a, b in quotients), max(-(-a//b) for a, b in quotients))

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def square(self):
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Box(lower // GRID, -(-max(self.lo**2, self.hi**2) // GRID))

    def intersect(self, other):
        lo, hi = max(self.lo, other.lo), min(self.hi, other.hi)
        assert lo <= hi
        return Box(lo, hi)

    def units(self, power):
        divisor = GRID // 10**power
        return [self.lo//divisor, -(-self.hi//divisor)]


ZERO = Box.coerce(0)
ONE = Box.coerce(1)
BROAD = (Box.between(0, F(1, 16)), Box.between(0, M), Box.between(-M, M))


def add(left, right):
    return tuple(a+b for a, b in zip(left, right, strict=True))


@dataclass(frozen=True)
class Jet:
    value: Box
    partials: tuple

    @classmethod
    def coerce(cls, value):
        return value if isinstance(value, cls) else cls(Box.coerce(value), (ZERO,)*4)

    def __neg__(self):
        return Jet(-self.value, tuple(-d for d in self.partials))

    def __add__(self, other):
        other = self.coerce(other)
        return Jet(self.value + other.value, add(self.partials, other.partials))

    __radd__ = __add__

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        return Jet(self.value*other.value,
                   add(tuple(d*other.value for d in self.partials),
                       tuple(self.value*d for d in other.partials)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        quotient = self.value / other.value
        return Jet(quotient, tuple((d-quotient*e)/other.value
                                   for d, e in zip(self.partials, other.partials, strict=True)))

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def square(self):
        return Jet(self.value.square(), tuple(2*self.value*d for d in self.partials))


def probability(ratio):
    if isinstance(ratio, Jet):
        p = probability(ratio.value)
        return Jet(p, tuple(2*p*(1-p)*d/ratio.value for d in ratio.partials))
    assert ratio.lo > 0
    lo, hi = (F(v, GRID) for v in (ratio.lo, ratio.hi))
    return Box.between(lo**2/(1+lo**2), hi**2/(1+hi**2))


def factors(row, t, h, c, e):
    if row == "3":
        return 1, c, t, h, c, 1
    sign = 1 if row == "1" else -1
    dt = 1 + t*e
    dh = 1 + h*(sign*e)
    a = type(dt).coerce(1-e)/dt
    return a, dh/dt, (t+e)/dt, (h*sign+e)/dh, dh/(1-e), sign


def blend(p, left, right):
    if isinstance(p, Jet):
        left, right = Jet.coerce(left), Jet.coerce(right)
        delta = right.value - left.value
        diff = tuple((1-p.value)*a + p.value*b + dp*delta
                     for a, b, dp in zip(left.partials, right.partials, p.partials, strict=True))
        return Jet(blend(p.value, left.value, right.value), diff)
    ends = [Box(q, q) for q in (p.lo, p.hi)]
    values = [(1-q)*left+q*right for q in ends]
    return Box(min(v.lo for v in values), max(v.hi for v in values))


def step(row, ratio, state, c, e):
    k, t, h = state
    a, d, j, g, gain, sign = factors(row, t, h, c, e)
    p = probability(ratio)
    a2, d2 = ONE if row == "3" else a.square(), d.square()
    mass = 1-k
    y = p*d2*mass
    z = blend(p, a2, d2)*mass
    out = (((1-z)/(1+z)).square(), (j.square()+g.square()*y)/(1+z), sign*j*g)
    return gain, out


def ratio_gain(row, h, c, e):
    if row == "3":
        return c
    sign = 1 if row == "1" else -1
    return (1+sign*e*h)/(1-e)


def matched_boxes(word, final_ratio, c, e):
    states = [BROAD for _ in range(len(word)+1)]
    for _ in range(12):
        ratios = [final_ratio] * (len(word)+1)
        for i in range(len(word)-1, -1, -1):
            ratios[i] = ratios[i+1] / ratio_gain(word[i], states[i][2], c, e)
        for i, row in enumerate(word):
            gain, image = step(row, ratios[i], states[i], c, e)
            ratios[i+1] = ratios[i+1].intersect(ratios[i]*gain)
            states[i+1] = tuple(a.intersect(b) for a,b in zip(states[i+1], image, strict=True))
    return ratios, states


def pauli(word, c):
    x, a, b, z = map(Box.coerce, (F(4, 5), F(3, 5), F(3, 5), 1))
    for row in word:
        x, a, b, z = (v if row == axis else v*c
                      for v, axis in zip((x, a, b, z), "3123", strict=True))
        norm = 1 + 2*x.square() + a.square() + b.square() + z.square()
        x, a, b, z = (2*x*(1+z)/norm, 2*(a+b*z)/norm,
                      2*(b+a*z)/norm, 2*(z+x.square()+a*b)/norm)
    return (a+b)/(2*x), (2*x+a+b).square()


def score(ratio, state):
    k, t, _ = state
    return (8-4*(ratio-1).square()/(1+ratio.square()))*(1-k)/(1+t).square()


def dot(left, right):
    return sum((a*b for a, b in zip(left, right, strict=True)), ZERO)


IDENTITY = tuple(tuple(ONE if i == j else ZERO for j in range(3)) for i in range(3))


def forward_sensitivity(word, cuts, c, e):
    # du_i = slopes_i dx_i + transfer_i du_0. The coordinates x_i are log ratios.
    slopes = (ZERO,)*3
    matched_rows = []
    min_denominator = GRID
    for row, (ratio, state) in zip(word, cuts, strict=True):
        r_jet = Jet(ratio, (ratio, ZERO, ZERO, ZERO))
        u_jets = tuple(Jet(v, (ZERO, *basis)) for v,basis in zip(state, IDENTITY, strict=True))
        gain, output = step(row, r_jet, u_jets, c, e)
        if isinstance(gain, Box):
            log_gradient = (ZERO,)*3
        else:
            assert gain.partials[0] == ZERO
            log_gradient = tuple(d/gain.value for d in gain.partials[1:])
        denominator = 1+dot(log_gradient, slopes)
        min_denominator = min(min_denominator, denominator.lo)
        transverse = tuple(v.partials[1:] for v in output)
        slopes = tuple((v.partials[0]+dot(j, slopes))/denominator
                       for v,j in zip(output, transverse, strict=True))
        matched = tuple(tuple(value-slope*a for value,a in zip(j, log_gradient, strict=True))
                        for j,slope in zip(transverse, slopes, strict=True))
        matched_rows.append(matched)
    assert min_denominator > 0
    return slopes, matched_rows


def extension_bound(word, final_ratio, c, e):
    ratios, states = matched_boxes(word, final_ratio, c, e)
    inlet = ratios[0]
    assert F(74, 100)*GRID < inlet.lo <= inlet.hi < F(76, 100)*GRID
    assert F(probability(inlet).lo, GRID) > F(1, 3)
    k, t, _ = states[-1]
    terminal = (-1/(1-k), -2/(1+t), ZERO)
    _, matched = forward_sensitivity(word, zip(ratios[:-1], states[:-1]), c, e)
    gradient = terminal
    for matrix in reversed(matched):
        gradient = tuple(dot(gradient, column) for column in zip(*matrix, strict=True))
    gk, gt, gh = gradient
    upper = [gk.units(60)[1], (gt+2*gh).units(60)[1], (gt-2*gh).units(60)[1]]
    assert max(upper) < 0, upper
    return upper


def forward_guide(word, inlet, c, e):
    ratio, state = inlet, (ZERO,)*3
    cuts = []
    for row in word:
        cuts.append((ratio, state))
        gain, state = step(row, ratio, state, c, e)
        ratio *= gain
    return ratio, state, cuts


def pure_guide(word, inlet, c, e):
    ratio, state, cuts = forward_guide(word, inlet, c, e)
    slopes, _ = forward_sensitivity(word, cuts, c, e)
    k, t, _ = state
    slope_x = 2*ratio/(1+ratio)-2*probability(ratio)-slopes[0]/(1-k)-2*slopes[1]/(1+t)
    return ratio, score(ratio, state), slope_x


def cells(lower, upper, count):
    cuts = [lower + (upper - lower) * F(i, count) for i in range(count + 1)]
    return zip(cuts[:-1], cuts[1:], strict=True)


def follow(transitions, word, tag=0):
    for row in word:
        tag = transitions[tag][int(row) - 1]
    return tag


def check_language(fixture):
    word = fixture["word"]
    transitions = fixture["transitions_123"]
    tags = range(16)
    assert len(transitions) == len(tags)
    assert all(len(edges) == 3 and all(tag in tags for tag in edges) for edges in transitions)
    assert len(word) == 49 and word.endswith("132")
    assert follow(transitions, word) == 10
    endings = {follow(transitions, word, tag) for tag in tags}
    assert endings == {10, 14} and endings & ACCEPTING == {10}
    assert follow(transitions, "111") == 9 and follow(transitions, "1112") == 14
    assert follow(transitions, "3", 9) == 14 and follow(transitions, "3", 14) == 9
    assert follow(transitions, word, 14) == 10
    suffix = word[-38:]
    mirror = suffix.translate(str.maketrans("12", "21"))
    assert [tag for tag in tags if follow(transitions, suffix, tag) == 10] == (
        fixture["retained_suffix_tag_10_preimages"]
    )
    assert [tag for tag in tags if follow(transitions, mirror, tag) == 4] == (
        fixture["mirror_suffix_tag_4_preimages"]
    )


def max_magnitude(box):
    return F(max(-box.lo, box.hi), GRID)


def optimizer_bounds(word, fixture, eta_lo, eta_hi):
    data = fixture["optimizer_input"]
    transitions = fixture["transitions_123"]
    tag = data["other_history_tag"]
    period = data["other_history_period"]
    suffix = data["other_history_suffix"]
    assert follow(transitions, data["other_history_prefix"]) == tag
    assert follow(transitions, period, tag) == tag
    assert follow(transitions, suffix, tag) == 10
    other_guide = period * data["other_guide_repetitions"] + suffix
    assert len(other_guide) == 221 and other_guide[-len(word):] != word
    n_center = other_guide.count("3")
    guide_error = 5 * F(5, 8)**(len(other_guide) - n_center) * F(17, 40)**n_center
    own_inlet = Box.coerce(F(data["own_trial_inlet"]))
    other_inlet = Box.coerce(F(data["other_trial_inlet"]))

    guide_excess = []
    other_gain = []
    for a, b in cells(eta_lo, eta_hi, 16):
        c = Box.between(1 - b, 1 - a)
        e = (1 - c) / (1 + c)
        ratio, trial_score, slope = pure_guide(word, own_inlet, c, e)
        d = max_magnitude(slope)
        assert F(3, 4)*GRID < ratio.lo <= ratio.hi < F(4, 3)*GRID
        assert d < F(2, 10**27)
        # Curvature bounds the log gain by 5*d^2/3. Use exp(-y) >= 1-y.
        upper = trial_score / (1 - F(5, 3)*d*d)

        other_ratio, other_score, other_slope = pure_guide(other_guide, other_inlet, c, e)
        assert F(3, 4)*GRID < other_ratio.lo <= other_ratio.hi < F(4, 3)*GRID
        # Bound the log-ratio shift to the optimizer using the mean-value theorem.
        delta = 2*max_magnitude(ratio - other_ratio) + F(10, 3)*d
        assert delta < F(1, 10**24)
        other_d = max_magnitude(other_slope)
        assert other_d < F(1, 10**24)
        loss = other_d*delta + F(3, 8)*delta**2
        other_lower = other_score * (1 - loss) - guide_error
        guide_excess.append((upper - T).units(60)[1])
        other_gain.append((other_lower - upper).units(60)[0])

    return max(guide_excess), min(other_gain)


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    fixture = json.loads(Path(__file__).with_name("fixture.json").read_text(encoding="utf-8"))
    check_language(fixture)
    eta_lo, eta_hi = map(F, fixture["eta_closed_interval"])
    assert eta_lo < eta_hi
    left, right = map(F, fixture["terminal_ratio_window"])
    assert F(3, 4) < left < right < F(4, 3)
    c = Box.between(1 - eta_hi, 1 - eta_lo)
    e = (1 - c) / (1 + c)

    lo_z, hi_z = F(3, 5), F(101, 100)**2
    assert all(16*z/3 > (1 + z)**2 for z in (lo_z, hi_z))
    assert F(e.lo, GRID)**2 / (1 + hi_z) > F(1, 400)
    assert 1 - (1 - eta_lo)**2 > F(1, 3) and F(1, 17)**2 > F(1, 400)

    word = fixture["word"]
    ratio, physical = pauli(word, c)
    chart_ratio, chart_state, _ = forward_guide(word, Box.coerce(F(3, 4)), c, e)
    chart = score(chart_ratio, chart_state)
    ratio.intersect(chart_ratio)
    physical.intersect(chart)
    assert left*GRID < ratio.lo <= ratio.hi < right*GRID
    for value in (physical, chart):
        assert (T - F(1, 10**9))*GRID < value.lo <= value.hi < (T - F(9, 10**10))*GRID

    native_cone = extension_bound(word, ratio, c, e)
    ratio_cone = [max(extension_bound(word, Box.between(a, b), c, e))
                  for a, b in cells(left, right, 8)]
    guide_excess, other_gain = optimizer_bounds(word, fixture, eta_lo, eta_hi)
    assert max(native_cone) <= -4716 and max(ratio_cone) <= -3071
    assert guide_excess < -10**19 and other_gain > 6 * 10**18
    bounds = {
        "native_excess_chart_e45": (chart - T).units(45),
        "native_excess_pauli_e45": (physical - T).units(45),
        "native_cone_upper_e60": native_cone,
        "ratio_cell_max_cone_upper_e60": ratio_cone,
        "optimized_guide_excess_upper_e60": guide_excess,
        "other_tail_gain_at_guide_optimizer_lower_e60": other_gain,
    }
    assert bounds == fixture["bounds"], bounds
    print(json.dumps(bounds, indent=2))


if __name__ == "__main__":
    main()
