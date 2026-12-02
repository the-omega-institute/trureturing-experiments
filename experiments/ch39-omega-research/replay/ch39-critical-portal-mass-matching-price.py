#!/usr/bin/env python3
"""Bound the quartic repair and the finite zero-mode Higgs mass matches."""

import json
from fractions import Fraction as F

from flint import arb, ctx


KK, TEV = 2*10**16, 1000
ANGLE = ("9.334e-8", "9.349e-8")
# Absolute difference-clock brackets from 32a07d2270399ed20447eff0fbadfecd4c3d6b36.
ZERO_ANGLES = (("9.33795355397e-8", "9.33795355399e-8"),
               ("9.34152325953e-8", "9.34152325955e-8"))
TOP = ("0.8573", "0.8659")
GAUGE = ("0.467453", "0.63811", "1.0583")
LAMBDA_MT = ("0.125", "0.128")
STAR = "26.90320645"
PORTAL = "0.02408"
DRIFT = "0.0007"
# q=6Y, weak and colour dimensions, copies, body mass in GeV.
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
SM_BETA = (F(41, 10), F(-19, 6), -7)
SM_MATRIX = ((F(199, 50), F(27, 10), F(44, 5)),
             (F(9, 10), F(35, 6), 12), (F(11, 10), F(9, 2), -26))
ADJOINT = (0, 2, 3)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    q = F(value)
    return arb(q.numerator)/q.denominator


def box(lo, hi):
    return arb(lo).union(arb(hi))


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def coefficients(field, dirac=False):
    q, weak, color, copies, _ = field
    casimir = (F(q*q, 60), F(3, 4) if weak == 2 else 0,
                F(4, 3) if color == 3 else 0)
    index = (casimir[0]*weak*color, F(color, 2) if weak == 2 else 0,
             F(weak, 2) if color == 3 else 0)
    matter = 1 if dirac else copies
    one_loop = F(4 if dirac else 1, 3)
    adjoint = F(20 if dirac else 2, 3)
    beta = tuple(matter*one_loop*ti for ti in index)
    matrix = tuple(tuple(matter*ti*(4*cj + (adjoint*ADJOINT[i] if i == j else 0))
                         for j, cj in enumerate(casimir)) for i, ti in enumerate(index))
    return beta, matrix


def scalar_tail(a):
    # Q[n+qde] >= 0.99 Q[n] >= 0.99 sum |n_i| for n != 0.
    z = (-arb("0.99")*a).exp()
    r = 2*z/(1-z)
    return 4*r + 6*r**2 + 4*r**3 + r**4


class GaugeFlow:
    def __init__(self, angle, star):
        self.twopi = 2*arb.pi()
        self.loop = 4*self.twopi**2
        self.masses2 = tuple(m*m+2*(q*KK*angle)**2 for q, _, _, _, m in FIELDS)
        self.thresholds = tuple((mass2/TEV**2).log()/2 for mass2 in self.masses2)
        self.a0 = arb(KK//TEV)**2
        self.initial = (*(2*self.twopi/arb(g)**2 for g in GAUGE),
                        2*box(*TOP).log())
        displacement = 6*arb(2).sqrt()*angle.upper()
        require(displacement < 1 and (1-displacement)**2 > arb("0.99"),
                "shifted periodic momentum bound")
        require((arb("0.12").sqrt()-displacement)**2 > arb("0.11999"),
                "shifted Dirac gap")
        a_star = self.a0*(-2*star).exp()
        require(a_star > 5, "Dirac trace bound time domain")
        self.scalar_tail = scalar_tail(a_star)
        self.dirac_tail = arb("4.1")*(-arb("0.11999")*(a_star-5)).exp()
        require(self.scalar_tail < arb("4e-737") and self.dirac_tail < arb("3.3e-89"),
                "full-tower terminal heat bounds")
        sectors = ((SM_BETA, SM_MATRIX), *(coefficients(row) for row in FIELDS),
                   *(coefficients(row, dirac=True) for row in FIELDS[:5]))
        self.betas = tuple(tuple(ball(value)/self.twopi for value in beta)
                           for beta, _ in sectors)
        self.matrices = tuple(tuple(tuple(ball(value)/(self.loop/2) for value in row)
                                    for row in matrix) for _, matrix in sectors)
        self.top_feedback = tuple(ball(value)/(self.twopi*self.loop)
                                  for value in (F(17, 10), F(3, 2), 2))
        self.top_damping = tuple(4*self.twopi*ball(value)/self.loop
                                 for value in (F(17, 20), F(9, 4), 8))

    def cell(self, t, h, state):
        left, right = (t+h, t) if h < 0 else (t, t+h)
        exp_lo = (-2*right).exp()
        exp_hi = (-2*left).exp()
        weights = tuple(
            (-exp_hi*mass2.upper()/TEV**2).exp().lower().union(
                ((-exp_lo*mass2.lower()/TEV**2).exp()+self.scalar_tail).upper())
            for mass2 in self.masses2
        )
        all_weights = (arb(1), *weights, *(arb(0).union(self.dirac_tail),)*5)
        pads = tuple(map(arb, (".0125", ".0125", ".0125", ".0005")))
        tube = tuple(s+arb(0, pad) for s, pad in zip(state, pads, strict=True))
        require(all(a > 0 for a in tube[:3]), f"gauge domain at t={t}")
        inv = tuple(1/a for a in tube[:3])
        z = tube[-1].exp()
        speeds = [-sum(weight*(beta[i]+dot(matrix[i], inv))
                       for weight, beta, matrix in zip(all_weights, self.betas,
                                                       self.matrices, strict=True))
                  + self.top_feedback[i]*z for i in range(3)]
        speeds.append(9*z/self.loop-dot(self.top_damping, inv))
        require(all(abs(h*v) < p for v, p in zip(speeds, pads, strict=True)),
                f"gauge/top first-exit enclosure at t={t}")
        gy, gw = ball(F(3, 5))*2*self.twopi*inv[0], 2*self.twopi*inv[1]
        linear = (12*z-9*gw-3*gy)/self.loop
        constant = (ball(F(3, 8))*(2*gw**2+(gw+gy)**2)-6*z**2)/self.loop
        sources = []
        for q, weak, _, _, _ in FIELDS:
            y = ball(F(q, 6))
            base = 3*y**2*gy**2
            if weak == 1:
                sources.append((base,))
            else:
                sources.append(tuple(base+ball(F(9, 4))*gw**2+sign*3*y*gy*gw
                                     for sign in (-1, 1)))
        require(all(b > 0 for row in sources for b in row), f"portal positivity at t={t}")
        endpoint = tuple(s+h*v for s, v in zip(state, speeds, strict=True))
        return endpoint, (abs(h), linear, constant, weights, sources)

    def cells(self, stop, step):
        state, t = self.initial, arb(0)
        sign = 1 if stop > 0 else -1
        distance = abs(stop)
        steps = int((distance/step).lower().floor().unique_fmpz())
        for i in range(steps+1):
            h = sign*step if i < steps else stop-t
            require(0 < abs(h) <= step, "positive final step within the step bound")
            state, cell = self.cell(t, h, state)
            yield t, cell
            t += h


def quartic_upper(value, h, linear, constant, loop):
    pad = arb("0.00015")
    tube = value+arb(0, pad)
    speed = (24*tube/loop+linear)*tube+constant
    require(abs(h*speed) < pad, "quartic comparison first-exit enclosure")
    return (value+h*speed).upper()


def ticks(value, scale):
    """Outward integer endpoints in units of 1/scale."""
    return [int((value*scale).lower().floor().unique_fmpz()),
            int((value*scale).upper().ceil().unique_fmpz())]


def replay():
    ctx.prec, ctx.threads = 128, 1
    angle, star = box(*ANGLE), arb(STAR)
    require(all(angle.contains(box(*bounds)) for bounds in ZERO_ANGLES),
            "both public absolute angle brackets lie within the replay domain")
    step = arb(1)/512
    flow = GaugeFlow(angle, star)
    loop = flow.loop
    value = arb(LAMBDA_MT[1]).upper()
    mt = -(arb(TEV)/arb("173.34")).log()
    for _, (h, linear, constant, _, _) in reversed(list(flow.cells(mt, step))):
        value = quartic_upper(value, h, linear, constant, loop)

    channels = [(i, j, field[2]*field[3])
                for i, field in enumerate(FIELDS) for j in range(field[1])]
    require(len(channels) == 10 and sum(n for _, _, n in channels) == 168,
            "weak eigenportal and complex zero-mode counts")
    additions = [arb(0) for _ in channels]
    local_sources = [arb(0) for _ in channels]
    high_source, common_pre_mass_source = arb(0), arb(0)
    max_t = max(t.upper() for t in flow.thresholds)
    for t, (h, linear, constant, weights, sources) in flow.cells(star, step):
        repair = arb(0)
        for k, (i, j, count) in enumerate(channels):
            source = sources[i][j].upper()
            if t < flow.thresholds[i].upper():
                local_sources[k] = max(local_sources[k], source)
            if t < max_t:
                common_pre_mass_source = max(common_pre_mass_source, source)
            high_source = max(high_source, source)
            wt = weights[i].upper()
            additions[k] = (additions[k]+h*wt*source/loop).upper()
            repair += count*wt*(arb(PORTAL)+additions[k])**2/loop
        value = quartic_upper(value, h, linear, constant+repair.upper(), loop)
    require(value < arb("-0.00069"), f"quartic endpoint upper {value} at initial cap {PORTAL}")
    require(common_pre_mass_source < arb("0.4664"), "all B < 0.4664 through the largest mass")

    e1 = arb(1).expint(1)/2
    max_mu = max(m2.upper() for m2 in flow.masses2).sqrt()
    local_a = flow.a0*(-2*max_t).exp()
    tail_exposure = max_t*scalar_tail(local_a)
    require(max_mu < arb("1.6e10") and max_t < arb("16.59"), "mass scale coverage")
    require(e1 < arb("0.11") and tail_exposure < arb("1e-670000000000"),
            "zero and nonzero momentum exposures")
    require((e1+tail_exposure)/loop < arb(DRIFT), "integrated additive portal drift")

    total = sum(copies*weak*color*mass2 for (_, weak, color, copies, _), mass2
                in zip(FIELDS, flow.masses2, strict=True))
    body_sum = sum(copies*weak*color*m*m for _, weak, color, copies, m in FIELDS)
    charge_sum = sum(copies*weak*color*q*q for q, weak, color, copies, _ in FIELDS)
    require(body_sum == 153*10**18 and charge_sum == 1254, "exact mass moments")
    lightest = min(m2.lower() for m2 in flow.masses2)
    single = lightest*(arb(PORTAL)-arb(DRIFT))/loop
    positive_sum = total*arb(PORTAL)/loop
    require(lightest > arb("6.96e18") and single > arb("1.02e15")
            and positive_sum > arb("1.35e18"), "finite matching prices")

    return {
        "quartic_endpoint_upper": value.str(12),
        "B_upper_in_full_quartic_window_e6": ticks(high_source, 10**6)[1],
        "B_upper_through_largest_mass_e6": ticks(common_pre_mass_source, 10**6)[1],
        "pre_mass_rows": [
            {"q": q, "body_mass_GeV": m, "copies": nr, "weak": w, "colour": c,
             "M_GeV": ticks(m2.sqrt(), 1),
             "B_upper_e6": [ticks(v, 10**6)[1] for v, (r, _, _)
                            in zip(local_sources, channels, strict=True) if r == i]}
            for i, ((q, w, c, nr, m), m2) in enumerate(zip(FIELDS, flow.masses2, strict=True))
        ],
        "E1_half": e1.str(12),
        "pre_mass_nonzero_layer_exposure_upper": tail_exposure.upper().str(10),
        "pre_mass_drift_upper": ((e1+tail_exposure)/loop).upper().str(12),
        "lightest_mass_squared_lower_GeV2": lightest.str(12),
        "mass_squared_sum_GeV2_units_1e16": ticks(total/10**16, 1),
        "one_channel_matching_lower_GeV2": single.lower().str(12),
        "positive_common_sum_lower_GeV2": positive_sum.lower().str(12),
        "largest_mass_upper_GeV": max_mu.upper().str(12),
        "scalar_heat_tail_at_star_upper": flow.scalar_tail.upper().str(10),
        "dirac_heat_weight_at_star_upper": flow.dirac_tail.upper().str(10),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, allow_nan=False))
