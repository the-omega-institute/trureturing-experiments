"""Outward audit in the (R, s**2, t, h) chart."""
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
UNIT = 10**179

def ceiling(n, d):
    return -(-n // d)

@dataclass(frozen=True)
class I:
    low: int
    high: int

    @classmethod
    def bounds(cls, low, high):
        return cls((low * UNIT).__floor__(), (high * UNIT).__ceil__())

    @classmethod
    def point(cls, value):
        return value if isinstance(value, cls) else cls.bounds(value, value)

    def __add__(self, other):
        if isinstance(other, D):
            return NotImplemented
        other = self.point(other)
        return I(self.low + other.low, self.high + other.high)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.high, -self.low)

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        if isinstance(other, D):
            return NotImplemented
        other = self.point(other)
        products = [x*y for x in (self.low, self.high) for y in (other.low, other.high)]
        return I(min(products)//UNIT, ceiling(max(products), UNIT))
    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.point(other)
        assert other.low > 0
        return I.bounds(min(Q(x, y) for x in (self.low, self.high)
                            for y in (other.low, other.high)),
                        max(Q(x, y) for x in (self.low, self.high)
                            for y in (other.low, other.high)))

    def out(self, digits):
        scale = 10**digits
        return [self.low * scale // UNIT, ceiling(self.high * scale, UNIT)]

    def square(self):
        endpoints = self.low**2, self.high**2
        minimum = 0 if self.low <= 0 <= self.high else min(endpoints)
        return I(minimum//UNIT, ceiling(max(endpoints), UNIT))

    def share(self):
        assert self.low >= 0
        return I.bounds(Q(self.low, self.low+UNIT), Q(self.high, self.high+UNIT))


@dataclass(frozen=True)
class D:
    a: I
    b: I
    row: tuple

    @classmethod
    def lift(cls, value):
        if isinstance(value, cls):
            return value
        return cls(I.point(value), I.point(value), (0, 0, 0, 0))

    def __add__(self, other):
        other = self.lift(other)
        return D(self.a + other.a, self.b + other.b,
                 tuple(x+y for x,y in zip(self.row, other.row)))
    __radd__ = __add__

    def __neg__(self):
        return D(-self.a, -self.b, tuple(-x for x in self.row))

    def __sub__(self, other):
        return self + -self.lift(other)

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        other = self.lift(other)
        # Use the opposite exact product expansion from the packaged checker.
        return D(self.a * other.a, self.b * other.b,
                 tuple(x*other.a + y*self.b for x,y in zip(self.row, other.row)))
    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.lift(other)
        first, second = self.a / other.a, self.b / other.b
        return D(first, second, tuple((x-y*second)/other.a
                                      for x,y in zip(self.row, other.row)))

    def square(self):
        return D(self.a.square(), self.b.square(),
                 tuple(x*(self.a+self.b) for x in self.row))

    def share(self):
        return D(self.a.share(), self.b.share(),
                 tuple(x/((1+self.a)*(1+self.b)) for x in self.row))

def step(state, row, c):
    ratio, u, t, h = state
    share = ratio.square().share()
    if row == '3':
        a, d, j, g = 1, c, t, h
        phase, signed_h = ratio * c, j * g
    else:
        e = (1 - c) / (1 + c)
        sign = 1 if row == '1' else -1
        sh = sign * e * h
        a, d = (1 - e) / (1 + e*t), (1 + sh) / (1 + e*t)
        j, g = (e + t) / (1 + e*t), (e + sign*h) / (1 + sh)
        phase, signed_h = ratio * (1 + sh) / (1 - e), sign*j*g
    y = (1 - u)*share*d.square()
    a_sq = 1 if a == 1 else a.square()
    z = (1 - u)*(1 - share)*a_sq + y
    s_new = (1 - z)/(1 + z)
    return phase, s_new.square(), (j.square() + g.square()*y)/(1 + z), signed_h

def score(state):
    r, u, t, _ = state
    return 4*(1-u)*(1+r)*(1+r)/((1+r*r)*(1+t)*(1+t))

def path(word, inlet, c):
    zero = I.point(0)
    states = [(inlet, zero, zero, zero)]
    for row in word:
        states.append(step(states[-1], row, c))
    return states

def dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def paired(a,b):
    return tuple(D(x,y,tuple(int(i == j) for i in range(4)))
                 for j,(x,y) in enumerate(zip(a,b,strict=True)))

def matrix(row, a, b, c):
    return tuple(d.row for d in step(paired(a,b), row, D.lift(c)))

def tangent(word, states, c):
    result = (1, 0, 0, 0)
    for row, state in zip(word, states[:-1], strict=True):
        result = tuple(dot(row, result) for row in matrix(row, state, state, c))
    return result

def compare(shared, a, b, target, c):
    # At each cut express its transverse difference in terms of the current
    # ratio difference and the initial transverse difference.
    mix = (0, 0, 0)
    product = ((1,0,0),(0,1,0),(0,0,1))
    divisor = UNIT
    for row, x, y in zip(shared, a[:-1], b[:-1], strict=True):
        ratio, *rows = matrix(row, x, y, c)
        den = ratio[0]+dot(ratio[1:],mix)
        assert den.low > 0
        divisor = min(divisor, den.low)
        mix = tuple((line[0]+dot(line[1:],mix))/den for line in rows)
        matched = tuple(tuple(j-g*h for j,h in zip(line[1:],ratio[1:]))
                        for line,g in zip(rows,mix))
        product = tuple(tuple(dot(line,col) for line in matched) for col in product)
    terminal_row = score((D.lift(target), *paired(a[-1], b[-1])[1:])).row[1:]
    coefficient = tuple(dot(terminal_row,col) for col in product)
    return dot(coefficient, tuple(y-x for x,y in zip(a[0][1:],b[0][1:]))), divisor

def main():
    data = json.loads((ROOT/'certificate/inputs.json').read_text())
    exp = json.loads((ROOT/'certificate/receipt.json').read_text())
    eta_lo, eta_hi = map(Q,data['eta_closed'])
    assert Q(16257, 20000) <= 1-eta_hi < 1-eta_lo <= Q(203233, 250000)
    c = I.bounds(1-eta_hi, 1-eta_lo)
    center = Q(data['R0'])
    radius = sum(map(Q,data['r_summands']))
    target = I.bounds(center/(1+2*radius), center*(1+2*radius))
    assert target.out(60) == exp['J_outward_e60']
    words, paths, errors, gaps = {}, {}, {}, {}
    for name in ('E','L'):
        it = data[name]
        word = it['period']*it['guide_periods']+it['ending']
        left,right = map(Q,it['inlet_bracket'])
        end_left = path(word,I.point(left),c)[-1][0]
        end_right = path(word,I.point(right),c)[-1][0]
        margins = (target.low-end_left.high,end_right.low-target.high)
        assert min(margins) > 0
        gaps[name] = [m*10**40//UNIT for m in margins]
        words[name], paths[name] = word, path(word,I.bounds(left,right),c)
        centers = word.count('3')
        errors[name] = 5*Q(17,40)**centers*Q(5,8)**(len(word)-centers)
        assert (len(word), centers, len(word)-centers) == tuple(exp['guide_words'][name].values())
    shared = words['E'][-73:]
    assert shared == exp['common_suffix'] == words['L'][-73:]
    assert words['E'][-74:] != words['L'][-74:]
    gain, divisor = compare(shared, paths['E'][-74:], paths['L'][-74:], target, c)
    assert divisor > 0
    error = errors['E']+errors['L']
    expanded = gain + I.bounds(-error,error)
    assert gain.out(100) == expanded.out(100) == data['approved_gain_e100'], (gain.out(100), expanded.out(100))
    assert Q(expanded.out(100)[0],10**100) > Q(data['strict_gain_lower'])
    e_lower = (score((target,*paths['E'][-1][1:]))-I.point(errors['E'])).out(15)[0]
    assert e_lower > 7*10**15
    costs = {k:(v*10**140).__ceil__() for k,v in
             [('E', errors['E']), ('L_or_W',errors['L']), ('sum',error), ('L_vs_W',2*errors['L'])]}
    assert costs == exp['weighted_score_error_upper_e140']
    assert errors['E'] < Q('1e-119') and max(error,2*errors['L']) < Q('1e-115')

    left,right = map(Q,data['E']['inlet_bracket'])
    midpoint = I.point((left+right)/2)
    a = paths['E']
    x0 = I.point(center)
    inverse = midpoint + (x0-path(words['E'],midpoint,c)[-1][0])/tangent(words['E'],a,c)[0]
    a = path(words['E'],inverse,c)
    deriv = tangent(words['E'],a,c)
    end = a[-1]
    sq = score(paired(end,end))
    slope = x0*dot(sq.row,deriv)/(sq.a*deriv[0])
    bound = Q(max(abs(slope.low),abs(slope.high)), UNIT)
    loss = 3*radius**2/40
    assert bound < 3*radius/40 and 0 < radius < Q(1,2)
    assert Q('1e-58') < loss < 1 and 7*loss/2 > 2*errors['E']
    rooted_rejected_ratio = path('1'+words['L'],I.point(Q(3,4)),c)[-1][0]
    assert rooted_rejected_ratio.high < target.low
    print(json.dumps({
        'grid_digits':179, 'signed_chart_coordinate':'u=s^2',
        'inlet_endpoint_separations_lower_e40':gaps,
        'forward_matching_denominator_lower_e12':divisor*10**12//UNIT,
        'guide_gain_e100':gain.out(100), 'certified_gain_e100':expanded.out(100),
        'E_score_lower_e15':e_lower, 'weighted_score_error_upper_e140':costs,
        'E_slope_abs_upper_e45':(bound*10**45).__ceil__(),
        'E_log_loss_e60':I.point(loss).out(60),
        'E_additive_loss_lower_e60':I.point(7*loss/2).out(60)[0],
        'bare_1V_ratio_e44':rooted_rejected_ratio.out(44)
    },indent=2))

if __name__ == '__main__':
    main()
