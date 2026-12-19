"""Recheck one strict profile using its exact matched-inlet endpoints."""
from fractions import Fraction as Q

GRID = 2**320
UNIT = 10**52
THRESHOLD = Q(196, 25)


def outward(low, high, scale=UNIT):
    return [(low * scale).__floor__(), (high * scale).__ceil__()]


class Box:
    def __init__(self, low, high):
        assert low <= high
        self.low, self.high = low, high

    @classmethod
    def make(cls, low, high=None):
        if isinstance(low, cls):
            return low
        left = low if isinstance(low, (int, Q)) else Q(low)
        right = left if high is None else Q(high)
        return cls(left.numerator * GRID // left.denominator,
                   -(-right.numerator * GRID // right.denominator))

    def endpoints(self):
        return Q(self.low, GRID), Q(self.high, GRID)

    def mid(self):
        return Q(self.low + self.high, 2 * GRID)

    def __add__(self, other):
        other = Box.make(other)
        return Box(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-Box.make(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            return NotImplemented
        other = Box.make(other)
        products = [a * b for a in (self.low, self.high) for b in (other.low, other.high)]
        return Box(min(products) // GRID, -(-max(products) // GRID))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Box.make(other)
        assert other.low > 0
        left, right = self.low * GRID, self.high * GRID
        low_d = other.low if left < 0 else other.high
        high_d = other.high if right < 0 else other.low
        return Box(left // low_d, -(-right // high_d))

    def square(self):
        endpoints = [self.low**2, self.high**2]
        low = 0 if self.low <= 0 <= self.high else min(endpoints)
        return Box(low // GRID, -(-max(endpoints) // GRID))


class Jet:
    def __init__(self, v, dr=0, dc=0):
        self.v, self.dr, self.dc = map(Box.make, (v, dr, dc))

    @classmethod
    def make(cls, value):
        return value if isinstance(value, cls) else cls(value)

    def __add__(self, other):
        other = Jet.make(other)
        return Jet(self.v + other.v, self.dr + other.dr, self.dc + other.dc)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.dr, -self.dc)

    def __sub__(self, other):
        return self + (-Jet.make(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = Jet.make(other)
        return Jet(self.v * other.v, self.dr * other.v + self.v * other.dr,
                   self.dc * other.v + self.v * other.dc)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Jet.make(other)
        value = self.v / other.v
        return Jet(value, (self.dr - value * other.dr) / other.v,
                   (self.dc - value * other.dc) / other.v)

    def square(self):
        twice = 2 * self.v
        return Jet(self.v.square(), twice * self.dr, twice * self.dc)


def evaluate(word, retention, inlet):
    r = Jet(inlet, dr=1)
    s = t = h = Jet(0)
    c = Jet(retention, dc=1)
    e = (1 - c) / (1 + c)
    for row in word:
        ratio_squared = r.square()
        p = ratio_squared / (1 + ratio_squared)
        if row == "3":
            a, d, j, g, sign = Jet(1), c, t, h, 1
            next_ratio = c * r
        else:
            sign = 1 if row == "1" else -1
            one_plus_eh = 1 + sign * e * h
            one_plus_et = 1 + e * t
            a = (1 - e) / one_plus_et
            d = one_plus_eh / one_plus_et
            j = (e + t) / one_plus_et
            g = (e + sign * h) / one_plus_eh
            next_ratio = r * one_plus_eh / (1 - e)
        side_mass = a.square()
        main_mass = d.square()
        radial_mass = 1 - s.square()
        y = radial_mass * p * main_mass
        z = radial_mass * (side_mass + p * (main_mass - side_mass))
        denominator = 1 + z
        s, t, h = (1 - z) / denominator, (j.square() + g.square() * y) / denominator, sign * j * g
        r = next_ratio
    score = 4 * (1 + r).square() * (1 - s.square()) / ((1 + r.square()) * (1 + t).square())
    log_slope = score.dr * r.v / (score.v * r.dr)
    return r, score, log_slope


def verify(spec, language):
    eta = Q(spec["strength"])
    retention = 1 - eta
    target = Q(spec["prescribed_terminal_ratio"])
    inlet_lo, inlet_hi = map(Q, spec["prescribed_direct_inlet_bracket"])
    routes = spec["routes"]
    assert len(routes) == 2
    assert [route["accepting_tag"] for route in routes] == [10, 4]
    swap = str.maketrans("12", "21")
    assert routes[0]["suffix"] == spec["suffix"] and spec["suffix"].endswith("132")
    assert routes[1]["suffix"] == spec["suffix"].translate(swap)
    assert routes[0]["period"] == "123" and routes[1]["period"] == "213"
    for route in routes:
        follow = language["follow"]
        entry = route["entry"]
        assert follow(route["prefix"], 0) == entry
        assert route["period_block"] == 2 * route["period"]
        assert follow(route["period_block"], entry) == entry
        assert follow(route["suffix"], entry) == route["accepting_tag"]
        assert route["accepting_tag"] in language["ACCEPTING"]

        word = route["period"] * spec["repetitions"] + route["suffix"]
        assert inlet_lo < inlet_hi and Q(3, 4) < target < Q(4, 3)
        assert evaluate(word, retention, inlet_lo)[0].v.endpoints()[1] < target
        assert target < evaluate(word, retention, inlet_hi)[0].v.endpoints()[0]
        ratio, score, _ = evaluate(word, retention, Box.make(inlet_lo, inlet_hi))
        assert ratio.dr.low > 0
        lo, hi = score.v.endpoints()
        error = 5 * Q(7, 10)**len(word)
        excess = outward(lo - error - THRESHOLD, hi + error - THRESHOLD)
        assert excess == spec["prescribed_ratio_excess_e52"] and excess[0] > 0
    return eta
