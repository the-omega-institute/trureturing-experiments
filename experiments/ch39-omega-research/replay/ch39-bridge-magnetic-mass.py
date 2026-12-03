"""Replay the one-loop bridge projection and full-shell mass-ratio exclusions."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from json import dumps
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import fraction


SOURCE_HASHES = {
    "ch39-locking-coupling-match.py": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "ch39-locking-scalar-spectrum.py": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-unit-shell-rational-bandwidth.py": "086bfe267189578c1f334832b96f1fe3c7a7e46329daa318a2cc59a88587004c",
    "ch39-weighted-arc-zero-phase.py": "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
}
BETA = (F(41, 10), F(-19, 6), F(-7))
VECTOR_INDICES = (0, 2, 3)
PROJECTION = (115, -333, 218)
BLOCK_CHARGES = (-4, 1, 6)
PHYSICAL_Y_BOUNDS = {1: (F("1.109"), F("25.71")), 6: (F(".301"), F("23.40"))}


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def bridge_indices():
    weights = [(-2, -2, -2, 3, 3), (0, 0, 0, 1, -1), (1, -1, 0, 0, 0)]
    pairs = list(combinations(range(5), 2))
    charges = {pair: sum(weights[0][i] for i in pair) for pair in pairs}
    assert Counter(charges.values()) == {-4: 3, 1: 6, 6: 1}
    return [tuple(F(sum((w[i]+w[j])**2 for i, j in pairs if charges[i, j] == charge),
                    2*dot(w, w)) for w in weights) for charge in BLOCK_CHARGES]


def physical_y_certificate(root, bandwidth):
    shell = run_path(str(root / "ch39-shell-clock-holonomy.py"))
    sites, directed, _ = shell["build"]()
    n = len(sites)
    scale = 10**8
    result = {}
    for charge, (lower, upper) in PHYSICAL_Y_BOUNDS.items():
        below = [[(F(0), F(0)) for _ in sites] for _ in sites]
        above = [row.copy() for row in below]
        fixed_degree = [0]*n
        clock_degree = [0]*n
        for (i, j), (a, b, pair) in directed.items():
            if i >= j:
                continue
            if (a, b) != (0, 0):
                clock_degree[i] += 1
                clock_degree[j] += 1
                continue
            fixed_degree[i] += 1
            fixed_degree[j] += 1
            x, y = pair
            norm = x*x+3*y*y
            if charge == 1:
                denominator = isqrt(norm*scale**2)
                real, imag = F(x*scale, denominator), F(y*scale, denominator)
            else:
                square = bandwidth["charge_phase"](pair, 2)
                multiply = bandwidth["multiply"]
                real, imag = multiply(multiply(square, square), square)
                assert real**2+3*imag**2 == 1
            below[i][j], below[j][i] = (-real, -imag), (-real, imag)
            above[i][j], above[j][i] = (real, imag), (real, -imag)
        for i in range(n):
            allowance = F(fixed_degree[i], scale) if charge == 1 else F(0)
            below[i][i] = fixed_degree[i]-lower-allowance, F(0)
            above[i][i] = upper-fixed_degree[i]-2*clock_degree[i]-allowance, F(0)
        result[charge] = {
            "lower": str(lower),
            "upper": str(upper),
            "lower_pivot_ticks": bandwidth["positive_pivots"](below),
            "upper_pivot_ticks": bandwidth["positive_pivots"](above),
        }
    return result


def verify(root):
    for filename, expected in SOURCE_HASHES.items():
        assert sha256((root / filename).read_bytes()).hexdigest() == expected, filename
    ctx.prec = 160
    bandwidth = run_path(str(root / "ch39-unit-shell-rational-bandwidth.py"))
    bandwidth["spectrum_certificate"](root)
    physical_y = physical_y_certificate(root, bandwidth)
    indices = bridge_indices()
    assert [dot(PROJECTION, row) for row in indices] == [201, -270, 69]
    assert sum(PROJECTION) == dot(PROJECTION, BETA) == 0
    assert dot(PROJECTION, VECTOR_INDICES) == -12
    assert [dot((5, 3, -8), row) for row in indices] == [0, -3, 3]

    weighted = run_path(str(root / "ch39-weighted-arc-zero-phase.py"))
    response = weighted["response"](3)
    num, den = fraction(response)
    phase = weighted["U"]
    weighted["positive_on_unit_interval"](num.diff(phase)*den-num*den.diff(phase))
    epsilon_max = response.subs(phase, 1)
    assert F(int(epsilon_max.p), int(epsilon_max.q)) < F("4.61e-5")
    target = F("21691.97")
    assert 1/F("4.61e-5") > target

    a = run_path(str(root / "ch39-locking-coupling-match.py"))["a"]
    _, scalar_indices = run_path(str(root / "ch39-locking-scalar-spectrum.py"))["spectrum"]()
    scalar = [-sum(a(index[i])*arb(abs(factor[-1])).log() for factor, index in scalar_indices.items()
                   if factor[-1])/12 for i in range(3)]
    input_inverse = [4*arb.pi()/a(g)**2 for g in (".467453", ".63811", "1.0583")]
    z = (arb(2).sqrt()*a(".61")).log()
    difference = [2*arb.pi()*inv-s for inv, s in zip(input_inverse, scalar)]
    log_ratio = (42*z-2-dot(PROJECTION, difference))/804
    assert 21680 < log_ratio.exp() < 21681
    t = (dot((5, 3, -8), difference)+a("18/6")-63*z)/67
    matching_scale = 1000*t.exp()
    vector_weak = a("7/2")*(5*(arb(4)*a(".61")).log()+3*z+25*(2*a(".61")).log())-a("33/6")
    log_x = (8*arb.pi()**2/a(".61")**2-a("19/6")*t+6*log_ratio-difference[1]+vector_weak)/6
    assert a("2.92") < log_x.exp() < a("2.93") < (4*arb.pi()).sqrt()
    assert matching_scale*(log_x-log_ratio).exp() > 1000

    upper_x = a(bandwidth["BOUNDS"][-4][1])
    lower_trial_y = a(bandwidth["BOUNDS"][2][0])
    lower_cw = a(PHYSICAL_Y_BOUNDS[1][0])
    upper_ww = a(PHYSICAL_Y_BOUNDS[6][1])
    trial_upper = (upper_x/lower_trial_y).sqrt()
    unsplit_upper = (upper_x/lower_cw).sqrt()
    split_upper = unsplit_upper*((upper_ww/lower_cw).log()*a("23/134")).exp()
    gap = a(target)/trial_upper
    assert trial_upper < a("26.17651") and gap > a("828.68")
    assert 1/gap < a(".001206738") and 1/gap**2 < a("1.456215e-6")
    assert 4*gap.log() > a("26.8793") and 2*gap.log()/arb.pi() > a("4.2779")
    assert unsplit_upper < a("4.586") and split_upper < a("7.740")
    assert a(target)/unsplit_upper > 4730 and a(target)/split_upper > 2802
    return {
        "hypercharges_6Y": BLOCK_CHARGES,
        "indices": [[str(x) for x in row] for row in indices],
        "physical_y_spectrum": physical_y,
        "trial_mass_ratio_upper": "26.17651",
        "physical_unsplit_ratio_upper": "4.586",
        "physical_split_effective_ratio_upper": "7.740",
        "required_cubic_branch_ratio_lower": str(target),
        "trial_relative_scale_lower": "828.68",
        "trial_y_mass_attenuation_upper": ".001206738",
        "trial_y_squared_mass_attenuation_upper": "1.456215e-6",
        "normalized_projected_inverse_coupling_deficit_lower": "4.2779",
        "ratio_at_g_low_point_61": log_ratio.exp().str(12),
    }


if __name__ == "__main__":
    print(dumps(verify(Path(__file__).resolve().parent), sort_keys=True))
