#!/usr/bin/env python3
"""Enclose the zero-Wilson heat-interpolated gauge flow with SM top feedback."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
D23 = (0, 1, -1)
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
GAUGE_INPUT = ("0.467453", "0.63811", "1.0583")
Y_TOP = ("0.8573", "0.8616", "0.8659")
PRIOR = "ch39-periodic-scalars-two-loop-flow.py"


def load_baseline():
    digest = "cc71c84cf431870984de4fd49d9f3990eb016f4e78dacb77b0706e6eb09f4a67"
    if sha256((HERE / PRIOR).read_bytes()).hexdigest() != digest:
        raise RuntimeError("pure-gauge replay digest")
    prior = run_path(str(HERE / PRIOR))
    for name, expected in prior["SOURCES"].items():
        prior["require"](sha256((HERE / name).read_bytes()).hexdigest() == expected, name)
    return prior


prior = load_baseline()
ball, box = prior["ball"], prior["box"]
dot, project, require, P = (prior[key] for key in ("dot", "project", "require", "P"))


def top_coefficients(source):
    # Weyl Q_3 and u_3^c in the same q=6Y normalization as the tower.
    q_index, q_casimir = source["invariants"](1, 2, 3)
    u_index, u_casimir = source["invariants"](-4, 1, 3)
    # In a real-scalar basis YY* is z per Q component and 2z per u^c.
    c = tuple(q + 2*u for q, u in zip(q_index, u_index, strict=True))
    d = tuple(3*(q + u) for q, u in zip(q_casimir, u_casimir, strict=True))
    require(c == (F(17, 10), F(3, 2), F(2)), "two-loop gauge top column")
    require(d == (F(17, 20), F(9, 4), F(8)), "one-loop top gauge row")
    require(dot(P, c) == 0 and dot(D23, c) == F(-1, 2), "top projections")
    print("Yukawa gauge column, top gauge row", tuple(map(str, c)), tuple(map(str, d)))
    return c, d


class TopFlow:
    # State (A1,A2,A3,p,D23,log(y_t**2)); the two differences are integrated directly.
    def __init__(self, betas, matrices, c, d, mass, y_top, scalar_tail, fermion_tail):
        self.two_pi = 2*arb.pi()
        self.norm = 2*self.two_pi**2
        self.initial_gauge = tuple(2*self.two_pi/ball(g)**2 for g in GAUGE_INPUT)
        self.mass_squared = (arb(10**12), (mass/1000)**2)
        self.initial_top = 2*y_top.log()
        rows = (*UNIT, P, D23)
        self.betas = tuple(tuple(ball(dot(row, b))/self.two_pi for row in rows)
                           for b in betas[:3])
        self.matrices = tuple(tuple(tuple(ball(x)/self.norm for x in project(row, B))
                                    for row in rows) for B in matrices[:3])
        # A'=-8π β_g/g³. Only g_j² converts to 4π/A_j.
        self.c = tuple(ball(dot(row, c))/(2*self.two_pi*self.norm) for row in rows)
        self.d = tuple(2*self.two_pi*ball(x)/self.norm for x in d)
        self.self_top = ball(F(9, 2))/self.norm
        self.tail = ball("0.00000001")
        for row, c_i in zip(rows, self.c, strict=True):
            all_rows = [project(row, B) for B in matrices]
            omitted = sum(k*(abs(ball(dot(row, b)))/self.two_pi
                             + sum(abs(ball(x)) for x in m)/(10*self.norm))
                          for k, b, m in zip((scalar_tail, scalar_tail, fermion_tail),
                                             betas[1:], all_rows[1:], strict=True))
            require(omitted < self.tail, "omitted heat forcing")
            gauge_lipschitz = sum(abs(ball(x)) for m in all_rows[:3] for x in m)/(100*self.norm)
            require(gauge_lipschitz + abs(c_i) < ball("0.25"), "gauge and projection Lipschitz")
        require(self.self_top + sum(self.d)/100 < ball("0.25"), "log top Lipschitz")

    def jets(self, t, state, order):
        # Derivatives along the zero-mode heat ODE, with q = log(y_t**2).
        inv = tuple(1/a for a in state[:3])
        z = state[5].exp()
        x = tuple(m*(-2*t).exp() for m in self.mass_squared)
        k = tuple((-a).exp() for a in x)
        weights = [(arb(1), *k)]
        if order >= 1:
            weights.append((arb(0), *(2*a*b for a, b in zip(x, k, strict=True))))
        if order >= 2:
            weights.append((arb(0), *(4*a*(a-1)*b for a, b in zip(x, k, strict=True))))
        b = [tuple(dot(w, column) for column in zip(*self.betas, strict=True)) for w in weights]
        matrix_rows = zip(*self.matrices, strict=True)
        columns = [tuple(zip(*r, strict=True)) for r in matrix_rows]
        B = [tuple(tuple(dot(w, column) for column in row) for row in columns) for w in weights]
        value = tuple(-bi-dot(row, inv)+c_i*z
                      for bi, row, c_i in zip(b[0], B[0], self.c, strict=True))
        value += (self.self_top*z-dot(self.d, inv),)
        if order == 0:
            return (value,)
        inv1 = tuple(-v*a**2 for v, a in zip(value[:3], inv, strict=True))
        z1 = z*value[5]
        first = tuple(-bi-dot(row, inv)-dot(old, inv1)+c_i*z1
                      for bi, row, old, c_i in zip(b[1], B[1], B[0], self.c, strict=True))
        first += (self.self_top*z1-dot(self.d, inv1),)
        if order == 1:
            return value, first
        inv2 = tuple(2*v*v*a**3-f*a*a
                     for v, f, a in zip(value[:3], first[:3], inv, strict=True))
        z2 = z*(value[5]**2+first[5])
        second = tuple(-bi-dot(row, inv)-2*dot(mid, inv1)-dot(old, inv2)+c_i*z2
                       for bi, row, mid, old, c_i in zip(b[2], B[2], B[1], B[0], self.c, strict=True))
        return value, first, (*second, self.self_top*z2-dot(self.d, inv2))

    def tube(self, t, h, state):
        span = t.union(t+h)
        pad = ball("0.1")
        tube = tuple(a+arb(0, pad) for a in state)
        require(all(a > 10 for a in tube[:3]) and tube[5] < 0, "positive gauge tube and y_t < 1")
        speed = self.jets(span, tube, 0)[0]
        require(all(h*(abs(v)+self.tail) < pad for v in speed), "first-exit tube")
        require(speed[3]+self.tail < 0, "strictly decreasing gauge projection")
        return span, tube, speed

    def advance(self, t, h, state):
        span, tube, _ = self.tube(t, h, state)
        value, first = self.jets(t, state, 1)
        second = self.jets(span, tube, 2)[2]
        # Compare full and zero-mode solutions with the same starting point.
        error = arb(0, (self.tail*h*(h/4).exp()).upper())
        return tuple(a+h*(v+h*(f/2+h*s/6))+error
                     for a, v, f, s in zip(state, value, first, second, strict=True))

    def evolve(self, endpoints):
        t, step = arb(0), ball(F(1, 512))
        gauge = self.initial_gauge
        state = (*gauge, dot(P, gauge), dot(D23, gauge), self.initial_top)
        results = []
        for end in endpoints:
            steps = max(0, int(float(((end-t)/step).lower()))-1)
            for _ in range(steps):
                state = self.advance(t, step, state)
                t += step
            h = end-t
            require(0 < h < 3*step, "bounded final step")
            state = self.advance(t, h, state)
            t = end
            results.append(state)
        return results


def certify_retuning(make_flow, y_top, times, masses, common_range, label):
    t_lo, t_hi = map(ball, times)
    m_lo, m_hi = map(ball, masses)
    all_masses = make_flow(m_lo.union(m_hi), y_top)
    left, right = all_masses.evolve((t_lo, t_hi))
    print(label, "P faces", left[3].str(10), right[3].str(10), flush=True)
    require(left[3] > 0 and right[3] < 0, "retuning time faces")
    time_span = t_lo.union(t_hi)
    for mass, sign in ((m_lo, -1), (m_hi, 1)):
        residual = make_flow(mass, y_top).evolve((time_span,))[0][4]
        print(label, "D23 face at mass", mass.str(10), ":", residual.str(12), flush=True)
        require(sign*residual > 0, "retuning mass face")
    # The first-exit tube above also covers all times between these two faces.
    common = all_masses.evolve((time_span,))[0][2]
    require(ball(common_range[0]) < common < ball(common_range[1]), "common coupling")
    print(label, "t", times, "m_H (GeV)", masses, "mu (GeV)",
          (1000*time_span.exp()).str(12), "common A", common.str(10), flush=True)


def main():
    ctx.prec, ctx.threads = 160, 1
    print("1 TeV gauge inputs", GAUGE_INPUT, "top interval and center", Y_TOP, flush=True)
    one_loop = run_path(str(HERE / "ch39-periodic-scalars-zero-wilson-crossing.py"))
    one_loop["main"]()
    model = run_path(str(HERE / one_loop["WINDING_REPLAY"]))
    source = run_path(str(HERE / "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"))
    gram = run_path(str(HERE / "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"))
    for name, digest in gram["SOURCE_HASHES"].items():
        gram["verify_source"](name, digest)
    gap, _, _, trace_five = gram["exposure_constants"]()
    require((model["COPIES"], model["MASS"], model["KK"], model["MATCHING_INPUT"])
            == (9, 10**9, 2*10**16, 10**3), "fixed model inputs")
    require(gap**2 > ball("0.1199999") and trace_five < ball("4.100001"), "five Dirac tower tail")
    betas, matrices = prior["coefficients"](model, source)
    c, d = top_coefficients(source)
    require(tuple(dot(P, b) for b in betas) == (44, 0, 0, 0), "one-loop projection")
    require(tuple(project(P, B) for B in matrices)
            == ((15, -13, 60), (90, -234, -216), (0, -16, 0), (10, -98, -96)), "gauge projections")
    a28 = (arb(2*10**13)*(-arb(28)).exp())**2
    scalar_tail = one_loop["flat_tail"](a28)
    fermion_tail = trace_five*(-(a28-5)*ball("0.12")).exp()

    def make_flow(mass, y_top):
        return TopFlow(betas, matrices, c, d, mass, y_top, scalar_tail, fermion_tail)

    y_all = box(Y_TOP[0], Y_TOP[2])
    fixed_flow = make_flow(box("13673.79465", "13673.79467"), y_all)
    t0 = fixed_flow.two_pi*dot(P, fixed_flow.initial_gauge)/44
    left_t, right_t = ball("24.7780"), ball("24.7795")
    original, left, right, end = fixed_flow.evolve((t0, left_t, right_t, arb(28)))
    d12 = (original[3]-2*original[4])/5
    print("original scale D12 and D23", d12.str(10), original[4].str(10), flush=True)
    require(ball("0.4583") < d12 < ball("0.4586")
            and ball("-0.65480") < original[4] < ball("-0.65457"), "original scale mismatch")
    print("fixed-mass P faces and D23 at low face",
          left[3].str(10), right[3].str(10), left[4].str(10), flush=True)
    require(left[3] > 0 and right[3] < 0 and left[4] < ball("-0.774"), "only possible crossing scale")
    _, _, bracket_speed = fixed_flow.tube(left_t, right_t-left_t, left)
    require(bracket_speed[4]+fixed_flow.tail < 0, "D23 decreases over fixed-mass projection root")
    print("fixed mass D23 < -0.774 at every possible crossing, t in [24.7780,24.7795]", flush=True)
    T = (arb(model["KK"])/model["MATCHING_INPUT"]).log()
    require(end[5] + fixed_flow.self_top*(T-28) < 0, "top stays below one up to M_KK")
    # Positive Yukawa contributions to A' strengthen the pure-gauge lower
    # bounds at a first exit. The full projection loses the Yukawa term exactly.
    prior["finish_to_kk"](end[:4], betas, matrices, trace_five, model)

    certify_retuning(make_flow, ball(Y_TOP[1]), ("24.772204", "24.772218"),
                     ("439325", "439470"), ("28.20155", "28.20163"), "central top")
    certify_retuning(make_flow, y_all, ("24.77217", "24.77225"),
                     ("438900", "439900"), ("28.2011", "28.2021"), "full top interval")


if __name__ == "__main__":
    main()
