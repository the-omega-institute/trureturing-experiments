"""Certify the four-octet T=34 bounds with the Python 3 standard library.

The global duration and physical-input estimates are from Issues #2764,
#2789 and #2859 of trureturing-books. The interval calculation below uses
these estimates to cover all minimizers in a small duration rectangle.
"""
from dataclasses import dataclass
from fractions import Fraction as Q

# Integers store endpoints in units of 10^-20. Operations round outward.
SCALE = 10**20


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    def reciprocal(self):
        assert self.lo > 0
        return Interval(SCALE**2 // self.hi, -(-SCALE**2 // self.lo))

    def padded(self, width):
        assert width.lo >= 0
        return Interval(self.lo - width.hi, self.hi + width.hi)

    def abs_bound(self):
        return Q(max(abs(self.lo), abs(self.hi)), SCALE)

    def display(self):
        return (self.lo / SCALE, self.hi / SCALE)


def iv(lower, upper=None):
    lower = Q(lower)
    upper = lower if upper is None else Q(upper)
    assert lower <= upper
    return Interval((lower * SCALE).__floor__(), (upper * SCALE).__ceil__())


def total(values):
    return sum(values, iv(0))


def atan(z):
    low = sum((-1)**k * z**(2*k+1) / (2*k+1) for k in range(20))
    return low, low + z**41 / 41


a, b = atan(Q(1, 5)), atan(Q(1, 239))
p, P = Q("3.14159265358979323846"), Q("3.14159265358979323847")
assert p < 16*a[0] - 4*b[1] <= 16*a[1] - 4*b[0] < P
ONE_LOOP = iv(1/(2*P), 1/(2*p))
TWO_LOOP = iv(1/(8*P**2), 1/(8*p**2))
DELTA_B = (Q(36, 5), Q(40, 3))
DELTA_B2 = (Q(2916, 25), Q(1120, 3))
ZERO, ONE = iv(0), iv(1)


def stages(u, v):
    # Each segment is autonomous. It works for point lengths and interval lengths.
    phases = ((iv(5), 0, 0, 0), (iv(29)-u, 1, 0, 0),
              (u-v, 1, 1, 0), (v, 1, 1, 1))
    for length, color, singlet, quintuplet in phases:
        assert length.lo > 0
        b = (Q(41, 10) + singlet*DELTA_B[0],
             -Q(19, 6) + quintuplet*DELTA_B[1], -7 + 4*color)
        B = ((Q(199, 50) + singlet*DELTA_B2[0], Q(27, 10), Q(44, 5)),
             (Q(9, 10), Q(35, 6) + quintuplet*DELTA_B2[1], 12),
             (Q(11, 10), Q(9, 2), -26 + 168*color))
        yield length, tuple(-ONE_LOOP*iv(x) for x in b), tuple(
            tuple(TWO_LOOP*iv(x) for x in row) for row in B)


def initial(e, s, a):
    e, s, a = map(Q, (e, s, a))
    return tuple(map(iv, (Q(3, 5)*(1-s)*e, s*e, 1/a)))


CORNERS = (
    initial("127.950", ".23119", ".1182"),
    initial("127.910", ".23139", ".1178"),
    initial("127.950", ".23139", ".1182"),
    initial("127.910", ".23119", ".1178"),
)
CENTER = initial("127.930", ".23129", ".1180")
NOMINAL = (Q("9.485491"), Q("9.315186"))
WITNESS = (Q("9.485470110"), Q("9.3151752057325"))


def matvec(matrix, vector):
    return tuple(total(b*v for b, v in zip(row, vector)) for row in matrix)


def velocity(linear, matrix, reciprocal):
    return tuple(a-b for a, b in zip(linear, matvec(matrix, reciprocal)))


def taylor(state, linear, matrix, order):
    # Taylor coefficients of A and 1/A, using the product identity A*(1/A)=1.
    a = [list(state)]
    r = [[x.reciprocal() for x in state]]
    a.append(velocity(linear, matrix, r[0]))
    for n in range(1, order):
        r.append(tuple(-r[0][j] * total(a[k][j]*r[n-k][j] for k in range(1, n+1))
                       for j in range(3)))
        a.append(tuple(value*iv(Q(-1, n+1)) for value in matvec(matrix, r[n])))
    return a


def solve(state, u, v):
    for length, linear, matrix in stages(iv(u), iv(v)):
        count = (Q(length.hi, SCALE)*32).__ceil__()
        h = length * iv(Q(1, count))
        powers = [ONE]
        for _ in range(5):
            powers.append(powers[-1]*h)
        for _ in range(count):
            tube = tuple(a.padded(iv(3)*h) for a in state)
            bound = taylor(tube, linear, matrix, 5)
            assert all(value.abs_bound() < 3 for value in bound[1])
            polynomial = taylor(state, linear, matrix, 4)
            state = tuple(total(polynomial[n][j]*powers[n] for n in range(5))
                          + bound[5][j]*powers[5] for j in range(3))
    return state[0]-state[2], state[1]-state[2]


def signed_corners(theta):
    return tuple(sign*solve(x, *theta)[component]
                 for sign, x, component in zip((ONE, -ONE, ONE, -ONE), CORNERS, (0, 0, 1, 1)))


def paired_field(state, linear, matrix):
    # A = A^- and D = A^+ - A^-. Each appended pair evolves a minus-corner
    # switch sensitivity S and the difference Z of the two switch sensitivities.
    a, d = state[:3], state[3:6]
    minus = tuple(x.reciprocal() for x in a)
    plus = tuple((x+y).reciprocal() for x, y in zip(a, d))
    product = tuple(x*y for x, y in zip(minus, plus))
    result = velocity(linear, matrix, minus) + matvec(
        matrix, tuple(r*x for r, x in zip(product, d)))
    for offset in range(6, len(state), 6):
        s, z = state[offset:offset+3], state[offset+3:offset+6]
        minus_rhs = matvec(matrix, tuple(r*r*x for r, x in zip(minus, s)))
        gap_rhs = matvec(matrix, tuple(
            q*q*y - x*g*r*(p+q) for p, q, r, x, y, g in
            zip(minus, plus, product, s, z, d)))
        result += minus_rhs + gap_rhs
    return result


def add_switch(state, j):
    a, d = state[j], state[3+j]
    minus, plus = a.reciprocal(), (a+d).reciprocal()
    coefficient = TWO_LOOP*iv(DELTA_B2[j])
    s, z = [ZERO]*3, [ZERO]*3
    s[j] = -ONE_LOOP*iv(DELTA_B[j]) - coefficient*minus
    z[j] = coefficient*d*minus*plus
    return state + tuple(s) + tuple(z)


def sensitivities(u, v, subdivision):
    weak_plus, weak_minus = CORNERS[2:]
    state = weak_minus + tuple(x-y for x, y in zip(weak_plus, weak_minus))
    for phase, (length, linear, matrix) in enumerate(stages(u, v)):
        if phase >= 2:
            state = add_switch(state, phase-2)
        count = (Q(length.hi, SCALE)*subdivision).__ceil__()
        h = length * iv(Q(1, count))
        step_domain = Interval(0, h.hi)
        caps = [Q(3)]*3 + [Q(".02")]*3 + (
            [Q(1)]*3 + [Q(".01")]*3)*max(0, phase-1)
        padding = tuple(iv(cap)*h for cap in caps)
        for _ in range(count):
            tube = tuple(x.padded(pad) for x, pad in zip(state, padding))
            slopes = paired_field(tube, linear, matrix)
            assert all(value.abs_bound() < cap for value, cap in zip(slopes, caps))
            tube = tuple(x + step_domain*s for x, s in zip(state, slopes))
            state = tuple(x+h*s for x, s in zip(state, paired_field(tube, linear, matrix)))
    # Return the minus-corner and the gap derivatives of G2.
    return ((state[7]-state[8], state[10]-state[11]),
            (state[13]-state[14], state[16]-state[17]))


def v_bound(weak_u, weak_v, u_distance, upper, witness):
    # Each weak reading supplies one side of the bound in v.
    u_slope = max(weak_u[0].abs_bound(), total(weak_u).abs_bound())
    v_slope = min(Q(-weak_v[0].hi, SCALE), Q(-total(weak_v).hi, SCALE))
    assert v_slope > 0
    slack = upper - min(Q(x.lo, SCALE) for x in witness[2:])
    return (slack + u_slope*u_distance)/v_slope


def replay():
    lower, upper = Q(".03430061237"), Q(".03430061239")
    witness = signed_corners(WITNESS)
    print("witness signed readings (display only)", [x.display() for x in witness])
    witness_upper = max(Q(x.hi, SCALE) for x in witness)
    assert witness_upper < Q(".0343006123851") < upper
    center_norm = max(x.abs_bound() for x in solve(CENTER, *NOMINAL))
    width = Q(".03267")
    assert center_norm < Q(".000000916")
    assert (upper + center_norm)/Q("1.05") < width
    u, v = (iv(x-width, x+width) for x in NOMINAL)
    assert iv(0, 13).lo < v.lo < v.hi < u.lo < u.hi < iv(0, 13).hi
    assert all(box.lo <= point.lo <= point.hi <= box.hi
               for box, point in zip((u, v), map(iv, WITNESS)))
    weak_u, weak_v = sensitivities(u, v, 16)
    u_distance = width + abs(NOMINAL[0]-WITNESS[0])
    v_distance = v_bound(weak_u, weak_v, u_distance, upper, witness)

    # Issue 2789 gives -dG1/du > 1.05 and |dG1/dv| < 4.
    # Use the two signed hypercharge readings to bound the distance in u.
    slack = upper - min(Q(x.lo, SCALE) for x in witness[:2])
    u_radius, v_radius = Q(".000904"), Q(".00000047")
    assert v_distance < v_radius
    assert (slack + 4*v_distance)/Q("1.05") < u_radius
    small_u, small_v = (iv(x-r, x+r) for x, r in
                        zip(WITNESS, (u_radius, v_radius)))
    assert u.lo <= small_u.lo < small_u.hi <= u.hi
    assert v.lo <= small_v.lo < small_v.hi <= v.hi
    weak_u, weak_v = sensitivities(small_u, small_v, 64)
    v_distance = v_bound(weak_u, weak_v, u_radius, upper, witness)
    assert v_distance < Q(".000000011")
    assert weak_u[1].abs_bound() < Q(".00000000758")
    assert weak_v[1].abs_bound() < Q(".0003155")
    print("local weak G2: minus-corner, gap derivatives (display only)",
          [[x.display() for x in row] for row in (weak_u, weak_v)])

    gap = total(witness[2:]) * iv(Q(1, 2))
    assert Q(gap.lo, SCALE) > Q(".0343006123837")
    gap_displacement = (weak_u[1].abs_bound()*u_radius
                        + weak_v[1].abs_bound()*v_distance)/2
    proved_lower = Q(gap.lo, SCALE) - gap_displacement
    print("duration half-width, u radius, tightened v distance",
          float(width), float(u_radius), float(v_distance))
    print("certified endpoints (display only)", float(proved_lower),
          max(x.display()[1] for x in witness))
    assert proved_lower > Q(".0343006123787") > lower
    print(f"{float(lower):.11f} < R_34 < {float(upper):.11f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the certificate assertions are checked.")
    replay()
