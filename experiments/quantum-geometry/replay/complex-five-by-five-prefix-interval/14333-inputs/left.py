"""Exact left-wing replay for the finite Chapter 39 crossing model."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import prod
from pathlib import Path
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
BARRIER = HERE / "sources" / "barrier.py"
EXPECTED = HERE / "expected"
SCALE = 10**12
PARTS = 16
DEPTH_LIMIT = 20


def pinned_model():
    probe = runpy.run_path(str(BARRIER))
    package = probe["load_pins"]()
    model = probe["load_pr"](package, probe["TARGET"])
    source = package["CORRECTION"] / package["CORRECTION_SCRIPT"]
    assert "r + 1 - ql" not in source.read_text()
    assert "extra_hi = (r + 1) * s_hi" in source.read_text()
    return probe, package, model


def interval(value):
    return [value * SCALE // 1, -(-value * SCALE // 1)]


def wing_floors(pr):
    cert = pr["cert"]
    s, a, budget, h, gamma, d = (pr[key] for key in ("s", "A", "B", "h", "gamma", "d"))
    lo, hi = pr["lo"], pr["hi"]
    sigma, endpoint_slope = pr["SIGMA"], pr["ENDPOINT_SLOPE"]
    young = pr["theta_young"]

    def joint(cell, parts=PARTS):
        yl, yu, fl, fu, ql, qu = cell
        assert pr["Y_LO"] <= yl <= yu <= pr["Y_HI"]
        assert 0 <= fl <= fu <= pr["F_JOIN"] and 0 <= ql <= qu <= 1
        assert fl + ql <= 1
        qu = min(qu, 1 - fl)
        wl, wu = h - yu - fu, h - yl - fl
        m = min(s, wl)
        assert m > s*d and 0 < wl <= wu < 1
        rho_l, rho_u = cert.rho(yl), cert.rho(yu)
        assert 0 < rho_l <= rho_u
        r_hi = min(pr["r_cap"], (budget - gamma*yl**2)/cert.c_pre)
        local_level = min(yu, max(yl, cert.c_pre/(2*gamma)))
        spread_bound = F(6, 5)*(budget - gamma*local_level**2 - cert.c_pre*(h-local_level))
        spread_bound = min(pr["SPREAD"], spread_bound)
        slope = F(2, 5)/yl
        x = 2-a-yu-fu
        x_min = x-slope*spread_bound
        assert 0 <= spread_bound <= pr["SPREAD"] and 1 <= x_min <= x < 2

        # Use the same r3 in the numerator and denominator of the surplus ratio.
        r3_min = max(s, wl)
        surplus = 25*young*r3_min/(8*(F(1, 8)+s+r3_min+9*fu/4))-1
        assert surplus > 0
        scalar = pr["scalar_floor"](yl, yu, fl, fu)
        scalar += rho_l*m*surplus*ql/2
        young_loss = young/(1-young)*9*s*fu/(32*(1-d))
        cd = 2*(1-r_hi+fl-d)-rho_u*(s/2+young_loss+s*surplus*qu/2)
        cz = 2*(s+fl)+rho_l*(s/5+cert.e4_extra*fl)
        cs = F(5, 6)-rho_u*s/(5*yl)
        assert min(cd, cz, cs) > 0
        # The scalar and first-order bound covers every slack when positive.
        if scalar > F(1, SCALE):
            return scalar, "first-minor surplus"

        k = hi(fu)
        inv = hi(1/m)
        linear_trace = hi((1-wl)/wl)/s
        top_trace = cert.top_trace
        z_trace = hi(5*yu/4)/s
        t_kernel = linear_trace*max(abs(s-wl), abs(s-wu))
        t_axis = t_kernel+k*hi(qu)/s
        theta = k*(inv+sigma*t_kernel)
        complement_cap = hi(pr["complement"](x_min))
        b_l, b_u = ql/(1-fl), min(1, qu/(1-fu))
        shift_l, shift_u = fl*b_l, fu*b_u
        assert 0 <= b_l <= b_u <= 1
        end = 2*(1-b_l)

        weight_k, weight_e = 3*rho_l*s*wl, rho_l*s*wl/2
        first_gain = rho_l*min(s*(1-d-r_hi), (1-s)*wl)
        assert first_gain > 0
        endpoint = first_gain*lo(fl)
        endpoint_root = first_gain*pr["ENDPOINT_ROOT"]
        floors = []
        for i in range(parts if end else 1):
            left, right = end*F(i, parts), end*F(i+1, parts)
            gain = min(1, left+2*shift_l)
            h3 = (x*x+(x-1)**2+(2*x-1)*gain)/12
            c3 = ((3-x)**2+(2-x)**2+(2*x-5)*gain)/12
            assert min(h3, c3) > 0
            # The independent complement ceiling needs no monotone substitution.
            complement = complement_cap
            complement_slope = F(0)
            if theta <= 1 and theta**2*h3 <= c3:
                complement = hi(c3)
                complement_slope = theta*F(5, 12)
            kernel = max(0, lo(h3)-theta*complement)
            kernel_slope = (hi((4*x-2+2*gain)**2/(576*h3))+complement_slope)*slope

            bottom = F(0)
            # At b = 1 the disk numerator is zero. A mixed tile can use its
            # clipped b_u = 1 throughout, including on the cap face.
            if ql < 1 and b_u < 1:
                signal = lo((1-b_u)*max(0, 1-b_u-right))
                cancellation = hi(qu)*(right/2+shift_u)
                disk = max(0, signal-cancellation)/(1-ql)
                axis_complement = min(1, b_u+right/2)
                bottom = max(0, disk-k*(inv*axis_complement+t_axis))

            best = scalar
            for share in (F(1), F(3, 4), F(1, 2)):
                support_k, support_e = share*kernel, share*bottom
                tangent_k, tangent_e = 2*weight_k*support_k, 2*weight_e*support_e
                trace_loss = tangent_k*k*sigma*complement_cap+tangent_e*k
                d_credit = cd-trace_loss*linear_trace
                z_credit = cz-trace_loss*linear_trace
                spread_credit = cs-tangent_k*kernel_slope
                if min(d_credit, z_credit, spread_credit) <= 0:
                    continue
                core = scalar+weight_k*support_k*(2*kernel-support_k)
                core += weight_e*support_e*(2*bottom-support_e)
                core -= (trace_loss*z_trace)**2/(4*z_credit)
                root = trace_loss*top_trace
                best = max(best, core-root**2/(4*d_credit))
                endpoint_credit = d_credit-endpoint*endpoint_slope
                if endpoint and endpoint_credit > 0:
                    best = max(best, core+endpoint-(root+endpoint_root)**2/(4*endpoint_credit))
            floors.append(best)
        return min(floors), "joint cofactor"

    return joint


def measure(cell):
    return prod(hi-lo for lo, hi in zip(cell[::2], cell[1::2]))


def cover(pr, joint, root):
    pending = [(root, 0)]
    leaves, missed = [], []
    while pending:
        cell, depth = pending.pop()
        if cell[2]+cell[4] > 1:
            leaves.append((cell, "entry cap", None, depth))
            continue
        floor = pr["exterior_floor"](*cell[:4])
        if floor > F(1, SCALE):
            leaves.append((cell, "three-plane", floor, depth))
            continue
        best, method = joint(cell)
        if best > F(1, SCALE):
            leaves.append((cell, method, best, depth))
        elif depth == DEPTH_LIMIT:
            missed.append((cell, best, depth))
        else:
            children = pr["rational_bisection"](cell, (0, 1, 2))
            left, right = children
            changed = [i for i in (0, 2, 4) if left[i+1] != cell[i+1]]
            assert len(changed) == 1
            i = changed[0]
            split = left[i+1]
            assert cell[i] < split < cell[i+1]
            assert left == cell[:i+1]+(split,)+cell[i+2:]
            assert right == cell[:i]+(split,)+cell[i+1:]
            assert sum(map(measure, children)) == measure(cell)
            pending.extend((child, depth+1) for child in reversed(children))
    assert sum(measure(row[0]) for row in leaves+missed) == measure(root)
    return leaves, missed


def experiment():
    probe, package, pr = pinned_model()
    joint = wing_floors(pr)
    prior = json.loads((EXPECTED / "guards.json").read_bytes())
    preliminary = pr["check_preliminary"]()
    assert json.loads(json.dumps(preliminary, default=str)) == prior["retargeted_guards"]
    residual = json.loads((EXPECTED / "residual.json").read_bytes())
    lower, seam, top = pr["Y_LO"], pr["RESIDUAL_BOX"][0], F(residual["root_y_f_q"][0])
    assert (lower, seam, top) == (F(57, 500), F(1, 4), F(61, 200))
    q_cuts = (F(0), F(1, 4), F(1, 2), F(3, 4), F(1))
    groups = {}
    table = []
    for name, (yl, yu) in (("inherited_left_wing", (lower, seam)),
                           ("extension_to_residual_face", (seam, top))):
        wing = (yl, yu, F(0), pr["F_JOIN"], q_cuts[0], q_cuts[-1])
        roots = [(yl, yu, F(0), pr["F_JOIN"], ql, qu) for ql, qu in zip(q_cuts, q_cuts[1:])]
        assert all(left[-1] == right[-2] for left, right in zip(roots, roots[1:]))
        assert sum(map(measure, roots)) == measure(wing)
        leaves, missed = [], []
        for root in roots:
            closed, open_tiles = cover(pr, joint, root)
            leaves.extend(closed)
            missed.extend(open_tiles)
        assert not missed, min(missed, key=lambda row: (measure(row[0]), row[0]))
        assert len({row[0] for row in leaves}) == len(leaves)
        cell, method, floor, _ = min((row for row in leaves if row[2] is not None),
                                     key=lambda row: row[2])
        groups[name] = {
            "root_y_f_q": wing,
            "closed_q_band_cuts": q_cuts,
            "exact_box_volume": measure(wing),
            "closed_leaves": len(leaves),
            "maximum_depth": max(row[3] for row in leaves),
            "methods": dict(sorted(Counter(row[1] for row in leaves).items())),
            "minimum_floor_interval_numerators": interval(floor),
            "worst_tile_y_f_q": cell,
            "worst_tile_method": method,
        }
        table.extend([[*cell, method, None if floor is None else interval(floor)[0], depth]
                      for cell, method, floor, depth in leaves])

    legacy_floor = pr["exterior_floor"](seam, seam, F(0), F(0))
    assert interval(legacy_floor) == [-568121564, -568121563]
    guard_witnesses = {}
    for name, point in {
        "q_zero": (seam, F(0), F(0)),
        "q_one": (seam, F(0), F(1)),
        "positive_f_cap": (seam, F(1, 100), F(99, 100)),
    }.items():
        floor, method = joint(probe["singleton"](point))
        assert floor > F(1, SCALE)
        guard_witnesses[name] = {"point_y_f_q": point, "method": method, "floor": interval(floor)}
    # The old diagonal regression catches accidental reuse of the earlier coefficient.
    correction = package["correction_witness"]()
    leaf_bytes = (json.dumps(table, default=str, separators=(",", ":"), allow_nan=False) + "\n").encode()
    summary = {
        "scope": "Exact finite crossing model under the pinned analytic reductions",
        "native_interface_obligation_proved": False,
        "trial": probe["TARGET"],
        "final_crossing": pr["s"],
        "preliminary": preliminary,
        "slack_range": {"delta": [0, pr["d"]], "z_lower": 0, "Delta": [0, pr["SPREAD"]],
                        "Delta_inequality": "All inherited admissible slacks, with tilewise spread bounds"},
        "coverage": groups,
        "missed_tiles": 0,
        "slice_count": PARTS,
        "floor_interval_denominator": SCALE,
        "three_plane_floor_at_y_1_over_4_f_0": interval(legacy_floor),
        "closed_face_joint_witnesses": guard_witnesses,
        "third_moment_linear_coefficient": "r + 1",
        "third_moment_regression": correction,
        "leaf_columns": ["y_lo", "y_hi", "f_lo", "f_hi", "q_lo", "q_hi",
                         "method", "floor_numerator_rounded_down_or_null", "depth"],
        "leaf_sha256": sha256(leaf_bytes).hexdigest(),
        "inherited_r259_residual_cover": residual,
    }
    return summary, leaf_bytes


if __name__ == "__main__":
    assert __debug__
    assert sys.argv[1:] in ([], ["--leaves"])
    summary, leaves = experiment()
    if sys.argv[1:]:
        sys.stdout.buffer.write(leaves)
    else:
        print(json.dumps(summary, default=str, indent=2, allow_nan=False))
