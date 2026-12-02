#!/usr/bin/env python3
"""Strict Arb tubes for the fixed two-mass, full-top Higgs boundary problem."""

from fractions import Fraction as F
from math import exp, log, pi
from flint import arb, ctx

MU0, KK = 1000, 2 * 10**16
WEAK = F("173.34")
STOP = F("26.90320645")
ANGLES = (F("9.334e-8"), F("9.349e-8"))
TOP = (F(".8573"), F(".8659"))
GAUGE = tuple(map(F, (".467453", ".63811", "1.0583")))
FAMILY = ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1))
FIELDS = tuple((rep, count, 10**9) for rep, count in
               zip(FAMILY, (10, 9, 9, 15, 9), strict=True)) + (
                   (FAMILY[0], 2, 0), (FAMILY[1], 1, 0))
SM = ((F(41, 10), F(-19, 6), -7),
      ((F(199, 50), F(27, 10), F(44, 5)),
       (F(9, 10), F(35, 6), 12),
       (F(11, 10), F(9, 2), -26)))
ADJOINT = (0, 2, 3)
TOP_COLUMN = (F(17, 10), F(3, 2), 2)
TOP_ROW = (F(17, 20), F(9, 4), 8)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def box(left, right):
    return ball(left).union(ball(right))


def coefficients(rep, count, fermion=False):
    """q=6Y, ranks include spectators; same coefficients as 32a07d227."""
    q, weak, color = rep
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0,
               F(4, 3) if color == 3 else 0)
    index = (casimir[0]*weak*color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    one = F(4, 3) if fermion else F(1, 3)
    adj = F(20, 3) if fermion else F(2, 3)
    return (tuple(count*one*ti for ti in index),
            tuple(tuple(count*ti*(4*cj + (adj*ADJOINT[i] if i == j else 0))
                        for j, cj in enumerate(casimir))
                  for i, ti in enumerate(index)))


SECTORS = (SM, *(coefficients(rep, n) for rep, n, _ in FIELDS),
           *(coefficients(rep, 1, True) for rep in FAMILY))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def closed_grid(end, step):
    """Partition [0,end] with exact rational closed cells."""
    for i in range(-(-end // step)):
        left = i*step
        yield left, min(left+step, end)


def flat_tail(a):
    x = (-a).exp()
    return 8*x*(1+x*x)/(1-x)**4


class Certificate:
    def __init__(self):
        self.two_pi = 2*arb.pi()
        self.norm = 2*self.two_pi**2
        self.beta = tuple(tuple(ball(x)/self.two_pi for x in b) for b, _ in SECTORS)
        self.matrix = tuple(tuple(tuple(ball(x)/self.norm for x in row) for row in m)
                            for _, m in SECTORS)
        self.top_column = tuple(ball(x)/(2*self.two_pi*self.norm) for x in TOP_COLUMN)
        self.top_row = tuple(2*self.two_pi*ball(x)/self.norm for x in TOP_ROW)
        self.initial = [*(2*self.two_pi/ball(g)**2 for g in GAUGE),
                        2*box(*TOP).log()]
        self.mass_sq = tuple(
            ball(F(m, MU0))**2 + 2*(abs(rep[0])*KK//MU0*box(*ANGLES))**2
            for rep, _, m in FIELDS)
        self.error = ball("1e-80")
        displacement = 6*arb(2).sqrt()*ball(ANGLES[1])
        require(displacement < ball(".12").sqrt(), "positive shifted Dirac root gap")
        require((ball(".12").sqrt()-displacement)**2 > ball(".11999"),
                "shifted Dirac gap from published half-role bound")
        require((1-displacement)**2 > ball(".99"), "shifted scalar nonzero gap")
        a = ball(F(KK, MU0))**2*(-2*ball(STOP)).exp()
        require(a > 1714, "terminal heat parameter")
        scalar_tail = flat_tail(ball(".99")*a)
        fermion_tail = ball("4.1")*(-(a-5)*ball(".11999")).exp()
        require(scalar_tail < ball("4e-737") and fermion_tail < ball("3.3e-89"),
                "published heat tail bounds")
        for bound in self.vector_tail([scalar_tail]*7+[fermion_tail]*5):
            require(bound < self.error, "full-tower omitted high-layer vector field")
        light_mass = arb(2).sqrt()*KK*ball(ANGLES[0])
        require(light_mass > ball("2.63e9"), "minimum shifted scalar mass in GeV")
        # On the whole weak segment a >= (KK/MU0)^2. Bound each
        # complete BSM heat weight, including the shifted zero modes.
        weak_a = ball(F(KK, MU0))**2
        weak_scalar = (-(light_mass/MU0)**2).exp() + flat_tail(ball(".99")*weak_a)
        weak_fermion = ball("4.1")*(-(weak_a-5)*ball(".11999")).exp()
        self.weak_error = ball("1e-60")
        for bound in self.vector_tail([weak_scalar]*7+[weak_fermion]*5, floor=8):
            require(bound < self.weak_error, "complete weak-segment BSM vector field")
        print("minimum shifted mass > 2.63e9 GeV; weak BSM vector field < 1e-60")
        print("higher-layer gauge vector field < 1e-80 on [0,STOP]")

    def vector_tail(self, weights, floor=10):
        return [sum(w*(abs(b[i])+sum(abs(x) for x in m[i])/floor)
                    for w, b, m in zip(weights, self.beta[1:], self.matrix[1:], strict=True))
                for i in range(3)]

    def cell(self, state, left, right, weak=False):
        h = right-left if not weak else left-right
        require(h > 0, "positive cell length")
        pad_a = ball(".02" if weak else ".025")
        pad_z = ball(".001")
        tube = [v+arb(0, pad_a) for v in state[:3]]
        ztube = state[3]+arb(0, pad_z)
        require(all(a > (8 if weak else 10) for a in tube) and ztube < 0, "physical coefficient tube")
        reciprocal = [1/a for a in tube]
        y2 = ztube.exp()
        if weak:
            weights = [arb(1)]
            error = self.weak_error
        else:
            lo, hi = (-2*right).exp(), (-2*left).exp()
            weights = [arb(1)]
            for mass_sq in self.mass_sq:
                low = (-hi*mass_sq.upper()).exp()
                high = (-lo*mass_sq.lower()).exp()
                weights.append(low.lower().union(high.upper()))
            error = self.error
        speed = []
        for i in range(3):
            rate = -sum(w*(b[i]+dot(m[i], reciprocal))
                        for w, b, m in zip(weights, self.beta[:len(weights)],
                                           self.matrix[:len(weights)], strict=True))
            speed.append(rate+self.top_column[i]*y2+arb(0, error))
        speed.append(ball(F(9, 2))/self.norm*y2-dot(self.top_row, reciprocal))
        require(all(h*abs(v) < pad_a for v in speed[:3]) and h*abs(speed[3]) < pad_z,
                "first-exit gauge and top tube")
        gy2 = ball(F(3, 5))*2*self.two_pi*reciprocal[0]
        gw2 = 2*self.two_pi*reciprocal[1]
        b = (12*y2-9*gw2-3*gy2)/(2*self.norm)
        c = (ball(F(3, 8))*(2*gw2**2+(gw2+gy2)**2)-6*y2**2)/(2*self.norm)
        signed_h = -h if weak else h
        return [v+signed_h*f for v, f in zip(state, speed, strict=True)], (h, b, c)

    def tubes(self, denominator):
        state = self.initial[:]
        high = []
        for left, right in closed_grid(STOP, F(1, denominator)):
            state, cell = self.cell(state, ball(left), ball(right))
            high.append(cell)
        low = []
        state = self.initial[:]
        distance = (ball(MU0)/ball(WEAK)).log()
        # A closed rational mesh of the normalized weak interval. Its exact
        # time endpoints are -s*log(1000/173.34); no float chooses a last cell.
        for left, right in closed_grid(F(1), F(1, 2*denominator)):
            state, cell = self.cell(state, -ball(left)*distance, -ball(right)*distance, True)
            low.append(cell)
        return list(reversed(low)), high

    def scalar(self, value, cells, backward=False):
        a = 24/(2*self.norm)
        pad = ball(".0003")
        for h, b, c in reversed(cells) if backward else cells:
            if backward:
                h = -h
            ends = []
            for endpoint in (value.lower(), value.upper()):
                tube = endpoint+arb(0, pad)
                speed = (a*tube+b)*tube+c
                require(abs(h*speed) < pad, "first-exit scalar endpoint tube")
                ends.append(endpoint+h*speed)
            # For each fixed gauge/top trajectory, scalar uniqueness
            # preserves order in either time direction.
            value = ends[0].lower().union(ends[1].upper())
        return value


def enclose(label, value, lower, upper):
    require(ball(lower) < value < ball(upper), label)
    print(f"{label}: {value.lower().str(14)} to {value.upper().str(14)}; "
          f"strictly in ({lower}, {upper})")


def rigorous(denominator):
    certificate = Certificate()
    scale = MU0*ball(STOP).exp()
    require(482963273787050 < scale < 482963273787051, "fixed matching scale")
    low, high = certificate.tubes(denominator)
    at_tev = certificate.scalar(arb(0), high, backward=True)
    at_weak = certificate.scalar(at_tev, low, backward=True)
    at_star = certificate.scalar(box(".125", ".128"), low+high)
    print(f"mesh {denominator}; high/weak cells {len(high)}/{len(low)}")
    enclose("critical at 1 TeV", at_tev, ".10780", ".11684")
    enclose("critical at 173.34 GeV", at_weak, ".13571", ".14594")
    enclose("weak [0.125,0.128] to star", at_star, "-.03015", "-.01178")


def independent(steps):
    """Point RK4 in g_i^2,y_t^2 coordinates, using the zero scalar modes."""
    norm = 16*pi*pi
    sectors = tuple((tuple(map(float, b)), tuple(tuple(map(float, row)) for row in m))
                    for b, m in SECTORS[:8])
    top_col = tuple(map(float, TOP_COLUMN))
    top_row = tuple(map(float, TOP_ROW))

    def rhs(t, state, angle):
        g, y = state[:3], state[3]
        weights = [1.0] + [
            exp(-(m*m+2*(rep[0]*KK*angle)**2)/(MU0*exp(t))**2)
            for rep, _, m in FIELDS]
        rates = [2*g[i]**2/norm * (
            sum(w*(b[i]+dot(m[i], g)/norm)
                for w, (b, m) in zip(weights, sectors, strict=True))
            - top_col[i]*y/norm) for i in range(3)]
        rates.append(2*y*(4.5*y-dot(top_row, g))/norm)
        gy, gw = .6*g[0], g[1]
        l = state[4]
        rates.append((24*l*l+(12*y-9*gw-3*gy)*l
                      +.375*(2*gw*gw+(gw+gy)**2)-6*y*y)/norm)
        return rates

    def integrate(state, left, right, angle):
        h = (right-left)/steps
        for i in range(steps):
            t = left+i*h
            k1 = rhs(t, state, angle)
            k2 = rhs(t+h/2, [v+h*k/2 for v, k in zip(state, k1, strict=True)], angle)
            k3 = rhs(t+h/2, [v+h*k/2 for v, k in zip(state, k2, strict=True)], angle)
            k4 = rhs(t+h, [v+h*k for v, k in zip(state, k3, strict=True)], angle)
            state = [v+h*(a+2*b+2*c+d)/6
                     for v, a, b, c, d in zip(state, k1, k2, k3, k4, strict=True)]
        return state

    for angle in (9.33795355398359e-8, 9.34152325954771e-8):
        for y in (.8573, .8616, .8659):
            init = [*(float(g)**2 for g in GAUGE), y*y, 0.]
            # Gauge/top flow is independent of lambda. Integrating a dummy
            # lambda=0 gives the same gauge/top terminal state.
            star = integrate(init, 0., float(STOP), angle)
            at_tev = integrate([*star[:4], 0.], float(STOP), 0., angle)
            at_weak = integrate(at_tev, 0., log(float(WEAK/MU0)), angle)
            forward = integrate([*at_weak[:4], .125], log(float(WEAK/MU0)),
                                float(STOP), angle)
            forward_hi = integrate([*at_weak[:4], .128], log(float(WEAK/MU0)),
                                   float(STOP), angle)
            require(.10780 < at_tev[4] < .11684 and .13571 < at_weak[4] < .14594,
                    "RK4 point critical values")
            require(-.03015 < forward[4] < forward_hi[4] < -.01178,
                    "RK4 point forward values")
            print(f"RK4 |d|={angle:.15g}, y={y}: {at_tev[4]:.10f}, "
                  f"{at_weak[4]:.10f}, [{forward[4]:.10f},{forward_hi[4]:.10f}]")


if __name__ == "__main__":
    ctx.prec, ctx.threads = 128, 1
    rigorous(256)
    rigorous(512)
    independent(8192)
