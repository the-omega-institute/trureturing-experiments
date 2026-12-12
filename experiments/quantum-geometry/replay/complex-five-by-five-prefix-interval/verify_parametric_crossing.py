"""Exact rational crossing certificate for the capped complex five-mode Gram."""

import argparse
from fractions import Fraction as F
import json
from math import isqrt

REFERENCE_S, GAMMA = F(69, 250), F(25, 24)
Y_LO, Y_HI = F(2, 25), F(23, 50)
D, R_CAP, F_CAP, SPREAD = F(1, 20), F(13, 25), F(9, 100), F(6, 125)
F_CORE, F_SMALL = F(21, 1000), F(3, 100000)
ROOT_GRID = 10**10
ENDPOINT_SLOPE = F(13, 50)
def sqrt_lower(value):
    assert value >= 0
    return F(isqrt(value.numerator * ROOT_GRID**2 // value.denominator), ROOT_GRID)


def sqrt_upper(value):
    lower = sqrt_lower(value)
    return lower if lower**2 == value else lower + F(1, ROOT_GRID)


SIGMA = sqrt_upper(F(3, 5))
ENDPOINT_ROOT = sqrt_upper(2 * ENDPOINT_SLOPE)


def overlap(trace):
    return (trace**2 + (trace - 1)**2) / 12


def complement(trace):
    return ((3 - trace)**2 + 1 + (2 - trace)**2) / 12


def constant_reciprocal_crossing_weight(s):
    return s * (2 + 1 / (9 * (3 + F(9, 20))))


def check_crossing(a, s):
    assert 0 < s < F(1, 2)
    assert 0 < a and 2 < 3 - a - a / s and 3 + a * (1 / s - 1) < 4
    assert 1 - 5 * a - s > 0


class Certificate:
    def __init__(self, trial, s):
        self.s = s
        self.c_pre = constant_reciprocal_crossing_weight(s)
        n0, young = F(1, 8) + 2 * s, F(19, 20)
        self.eta = 25 * young * s / 8 - n0
        self.lam = s / (2 * n0)
        self.j1_delta = s / 2 + self.lam + young / (1 - young) * 9 * s * F_CAP / (32 * (1 - D))
        self.e4_extra = (1 + (2 - D) * s) / 5
        self.top_trace = sqrt_upper(F(2)) * (1 / s - 1)
        a = 3 - trial / 5
        self.a = a
        self.h = h = 1 - a - s
        self.b = b = 50 * a**2 / 3
        defect = b - self.c_pre * h + self.c_pre**2 / (4 * GAMMA)
        check_crossing(a, s)
        check_crossing(a, REFERENCE_S)
        assert b == GAMMA * (4 * a)**2
        assert 6 * F(9, 40)**2 > b
        assert F(7, 80) + b / F(21, 10) < F(1, 4)

        # The reference crossing restricts the spread of the same pencil.
        ref_c = constant_reciprocal_crossing_weight(REFERENCE_S)
        ref_h = 1 - a - REFERENCE_S
        assert 0 < Y_LO < ref_c / (2 * GAMMA) < Y_HI < 4 * a
        assert all(GAMMA * y**2 + ref_c * (ref_h - y) > b for y in (Y_LO, Y_HI))
        assert 0 < defect and F(6, 5) * defect < SPREAD
        self.preliminary = {
            "a_max": str(a),
            "budget_max": str(b),
            "h": str(h),
            "eta": str(self.eta),
            "reference_crossing": str(REFERENCE_S),
            "reference_endpoint_excesses": [
                str(GAMMA * y**2 + ref_c * (ref_h - y) - b) for y in (Y_LO, Y_HI)
            ],
            "defect_upper": str(defect),
            "R_upper": str((b - GAMMA * Y_LO**2) / self.c_pre),
        }
        assert (b - GAMMA * Y_LO**2) / self.c_pre < R_CAP
        assert R_CAP + 2 * D < 1 and 2 * D * (1 - D - R_CAP) > defect
        assert 2 * (1 - R_CAP - D) > D / 2
        assert s + R_CAP + D < 1 and 1 - D > max(s, R_CAP + D)
        assert 0 < F_SMALL < F(2, 125) < F_CORE < F_CAP < s
        assert h - Y_HI - F_CAP > 0 and 1 - a - Y_HI - F_CAP - 5 * SPREAD > 0
        assert self.rho(Y_HI) / 2 < 2 and F(9, 4) * F_CORE < self.eta
        assert F(5, 12)**2 > F(1, 6)
        assert 1 / (2 * (1 + sqrt_lower(1 - D))) <= ENDPOINT_SLOPE
        assert (1 + 4 * F_CORE) / 9 < 1
        self.spread_credit = F(5, 6) - self.rho(Y_HI) * 5 * s / 2
        assert self.spread_credit > 0
        assert 2 * (1 - R_CAP - D) - self.rho(Y_HI) * self.j1_delta > 0

    def rho(self, y):
        return F(5, 9) / (3 + F(7, 40) + (self.b - GAMMA * y**2) / F(21, 20))

    def scalar(self, yl, yu, fl, fu):
        s = self.s
        w = self.h - yu - fu
        vertex = min(max(s / GAMMA, yl), yu)
        bracket = (
            s * (self.h - yu) / 5 + self.e4_extra * fl * w
            + s * w + min(s, w) * (w + s) / 2
            - self.lam * max(0, F(9, 4) * fu - self.eta)
        )
        rho = self.rho(yl if bracket >= 0 else yu)
        return GAMMA * vertex**2 + 2 * s * (self.h - vertex) - self.b + 2 * fl * w + rho * bracket

    def cap(self, yl, yu, fl, fu):
        s = self.s
        assert fl == fu == 0
        r = self.h - yu
        vertex = min(max((s + F_CAP) / GAMMA, yl), yu)
        rho_lo, rho_hi = self.rho(yl), self.rho(yu)
        assert 2 * (1 - R_CAP - D) - D / 2 > rho_hi * s * (2 - self.a - yl) / 4
        assert F(5, 6) > rho_hi * 5 * s * (self.h - yl) / 4
        return (
            GAMMA * vertex**2 + 2 * (s + F_CAP) * (self.h - vertex)
            - self.b - 2 * F_CAP**2 + rho_lo * s * r / 5
            + rho_lo * s * r * (2 - self.a - yu) / 4
        )

    def interior(self, yl, yu, fl, fu):
        s = self.s
        base = self.scalar(yl, yu, fl, fu)
        wl, wu = self.h - yu - fu, self.h - yl - fl
        rho_lo, rho_hi = self.rho(yl), self.rho(yu)
        r_hi = min(R_CAP, (self.b - GAMMA * yl**2) / self.c_pre)

        x = 2 - self.a - yu - fu
        spread_slope = F(2, 5) / yl
        x_min = x - spread_slope * SPREAD
        assert 1 <= x_min <= x <= 2
        comp_hi = sqrt_upper(complement(x_min))
        k = sqrt_upper(fu)
        bottom_trace = sqrt_upper((1 - wl) / wl) / s
        theta = k * (
            sqrt_upper(1 / min(s, wl)) + SIGMA * bottom_trace * max(abs(s - wl), abs(s - wu))
        )
        if theta > 1 or theta**2 * overlap(x) > overlap(3 - x):
            return base
        q = sqrt_lower(overlap(x)) - theta * sqrt_upper(overlap(3 - x))

        # At most this lower prefactor is needed, due to the positive part of 1-Q.
        endpoint_weight = rho_lo * min(s * (1 - D - r_hi), (1 - s) * wl)
        assert endpoint_weight > 0
        endpoint_intercept = sqrt_lower(fl)
        endpoint = endpoint_weight * endpoint_intercept

        weight = 3 * rho_lo * s * wl
        delta_base = 2 * (1 - r_hi + fl - D) - rho_hi * self.j1_delta
        z_base = 2 * (s + fl)

        # Each choice is a valid supporting line to the squared positive part.
        candidates = [base]
        for factor in (F(1), F(9, 10)):
            t = factor * max(0, q)
            tangent = 2 * weight * t
            trace_loss = tangent * comp_hi * k * SIGMA
            linear_loss = trace_loss * bottom_trace
            z_credit = z_base - linear_loss
            spread_credit = self.spread_credit - tangent * F(5, 12) * (1 + theta) * spread_slope
            if min(z_credit, spread_credit) <= 0:
                continue
            z_root = trace_loss * sqrt_upper(F(5, 4) * yu) / s
            for use_endpoint in (False, True):
                if use_endpoint and not endpoint:
                    continue
                first_order_gain = endpoint if use_endpoint else 0
                delta_credit = delta_base - linear_loss - first_order_gain * ENDPOINT_SLOPE
                if delta_credit <= 0:
                    continue
                delta_root = trace_loss * self.top_trace
                if use_endpoint:
                    delta_root += endpoint_weight * ENDPOINT_ROOT
                candidates.append(
                    base + first_order_gain + weight * (2 * t * q - t**2)
                    - delta_root**2 / (4 * delta_credit) - z_root**2 / (4 * z_credit)
                )
        return max(candidates)


def cover(bound, fl, fu, margin):
    pending = [(Y_LO, Y_HI, fl, fu, 0)]
    least = None
    accepted = 0
    while pending:
        yl, yu, fl, fu, depth = pending.pop()
        lower = bound(yl, yu, fl, fu)
        if lower > margin:
            accepted += 1
            candidate = (lower, yl, yu, fl, fu)
            least = min(least, candidate) if least else candidate
        else:
            if depth >= 26:
                raise ValueError(f"Uncertified tile {(yl, yu, fl, fu)}, lower bound scaled down to 10^-12: {lower * 10**12 // 1}")
            if yu - yl >= fu - fl:
                mid = (yl + yu) / 2
                pending += [(yl, mid, fl, fu, depth + 1), (mid, yu, fl, fu, depth + 1)]
            else:
                mid = (fl + fu) / 2
                pending += [(yl, yu, fl, mid, depth + 1), (yl, yu, mid, fu, depth + 1)]
    assert least is not None
    scale = 10**12
    rounded = F(least[0] * scale // 1, scale)
    return {
        "closed_tiles": accepted,
        "strict_margin": str(margin),
        "minimum_tile_floor_rounded_down": str(rounded),
        "minimizing_tile_ylo_yhi_flo_fhi": list(map(str, least[1:])),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trial", type=F, default=F(179227, 12500))
    parser.add_argument("--crossing", type=F, default=F(5427, 20000))
    parser.add_argument("--margin", type=F, default=F(1, 50000))
    args = parser.parse_args()
    assert args.margin > 0
    cert = Certificate(args.trial, args.crossing)
    windows = [
        ("low", cert.interior, F(0), F_SMALL),
        ("remaining", cert.interior, F_SMALL, F(2, 125)),
        ("middle", cert.interior, F(2, 125), F_CORE),
        ("high_start", cert.scalar, F_CORE, F_CORE),
        ("high_end", cert.scalar, F_CAP, F_CAP),
        ("spectral_cap", cert.cap, F(0), F(0)),
    ]
    covers = {}
    for name, bound, fl, fu in windows:
        checked = cover(bound, fl, fu, args.margin)
        if name == "spectral_cap":
            checked["f_interval"] = [str(F_CAP), "1"]
            checked["minimizing_tile_ylo_yhi"] = checked.pop("minimizing_tile_ylo_yhi_flo_fhi")[:2]
        else:
            checked["f_interval"] = list(map(str, (fl, fu)))
        covers[name] = checked

    y, f = F(8, 25), F(1, 200)
    scalar = cert.scalar(y, y, f, f)
    excess = cert.interior(y, y, f, f)
    if args.trial == F(71693, 5000) and args.crossing == REFERENCE_S:
        assert scalar == -F(9158957513, 1649398425000)
        assert excess > F(249, 100000)
    print(json.dumps({
        "trial_trace": str(args.trial),
        "crossing_threshold": str(args.crossing),
        "preliminary": cert.preliminary,
        "y_window": list(map(str, (Y_LO, Y_HI))),
        "closed_tiles_total": sum(case["closed_tiles"] for case in covers.values()),
        "covers": covers,
        "former_scalar_gap": {
            "y": str(y), "f": str(f), "scalar_floor": str(scalar),
            "excess_floor_rounded_down": str(F(excess * 10**12 // 1, 10**12)),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
