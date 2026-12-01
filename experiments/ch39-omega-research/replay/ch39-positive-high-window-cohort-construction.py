#!/usr/bin/env python3
"""Arb certificate for the positive sharp-threshold crossing at 10^13 GeV."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-light-higgs-minimal-lepton-pair-count.md":
        "1b36876b162a967a822207bc3cb45144a334d83a74c97c9f6177442f474ac522",
    "ch39-light-higgs-minimal-lepton-pair-count.py":
        "ce713b064bde4f13f713098f51449afd87feb7efe46aa864044ff31f6b3dc2bd",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
}
NATIVE = "ch39-three-chiral-vectorlike-resonance-extension.py"
PAIR_COUNT = "ch39-light-higgs-minimal-lepton-pair-count.py"

ENERGY = 10**13
COPIES = 2_760_000_000_000
LEPTON_LINES = 4
SHORT_LINES = 1 + 2 * COPIES + LEPTON_LINES
ACTIVE_LINES = COPIES + LEPTON_LINES
H = (F("129.5"), F("129.6"))
Z = (F(126), F("129.4"))
MASS = (F(1100), F(5000))
SUM_ANGLE = (F("0.49"), F("0.51"))


def verify_lower_bound(t, t0_upper, g2_min, pair_count):
    ball = pair_count["ball"]
    mu0, h_max = pair_count["MU0"], pair_count["H_MAX"]
    weak_budget = 8 * arb.pi()**2 / ball(g2_min)**2 - ball(pair_count["SM"][1]) * t
    f_zero = ball(F(h_max, ENERGY)).log1p()
    f_t = ball(F(h_max, mu0)).log1p()
    low_mass_allowance = 6 * weak_budget * (f_t - f_zero) / t
    lower = (21 * (t - t0_upper) - low_mass_allowance) / (16 * f_zero)
    assert lower > ball("6.2293e11")
    assert SHORT_LINES < 9 * lower and ACTIVE_LINES < ball("4.44") * lower
    print("lower bound on short lines with charged exposure >", lower.lower().str(15))


def verify_geometry(native, pair_count):
    ball = pair_count["ball"]
    kk, mu0 = pair_count["KK"], pair_count["MU0"]
    assert 0 < H[0] <= H[1] <= pair_count["H_MAX"] and 0 < Z[0] < Z[1] < H[0]
    assert mu0 < ENERGY - Z[1] - H[1] and mu0 < MASS[0]
    assert MASS[1]**2 + 4 * H[1]**2 < ENERGY**2
    assert F(ENERGY - Z[0] + H[1], kk) < F("0.00101")
    delta = ball(H[1]) / (kk * arb(2).sqrt())
    phase_width = arb(ENERGY) / (kk * arb(2).sqrt()) + 3 * delta
    phase_width += ball(MASS[1]) / (kk * ball(F(10, 3)).sqrt())
    assert phase_width < ball("0.001")
    assert F(1, 3) - F("0.001") > F(ENERGY, kk)

    for label, q, eps in native["FIELDS"]:
        r = q * eps
        # The centers modulo one come from d=1/3 and f=-d*e or f=0.
        assert ((r - 1) % 3 == 0) == (label in ("Q", "U", "D"))
        assert (r + 1) % 3 != 0
        assert (r % 3 == 0) == (label in ("L", "E", "N"))
    assert tuple(q * eps - 1 for _, q, eps in native["FIELDS"][:3]) == (0, 3, -3)
    assert tuple(q * eps // 3 for _, q, eps in native["FIELDS"][3:]) == (-1, -2, 0)

    # The norm coefficients along (1,-1) and (1,1) in the native Gram.
    def norm_squared(x, y):
        return F(4, 3) * (x * x + y * y) + F(2, 3) * x * y

    assert norm_squared(1, -1) == 2 and norm_squared(1, 1) == F(10, 3)
    assert norm_squared(2, 0) == 2 + F(10, 3)
    assert 1 - F("0.00101") > F(ENERGY, kk)
    # For all x+y in the chosen band, (x,1/2+y) stays away from the long lattice.
    sum_offset = max(F(1, 2) - SUM_ANGLE[0], SUM_ANGLE[1] - F(1, 2))
    assert ball(sum_offset) / 2 + delta / 6 < ball(F(1, 60))
    assert F(2, 5)**2 / 8 > F(ENERGY, kk)**2
    assert SUM_ANGLE[0]**2 / 2 > F(ENERGY, kk)**2
    assert arb(3).sqrt() / arb.pi() > ball(F(1, 2)) > ball(F(ENERGY, kk)**2)
    assert kk - H[1] > ENERGY
    area = ball(SUM_ANGLE[1] - SUM_ANGLE[0]) * ball(H[1] - H[0])
    area /= 6 * arb(2).sqrt() * kk
    assert ball("2.35e-20") < area < ball("2.36e-20")

    u, v = (1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3)
    w = tuple(-a-b for a, b in zip(u, v))
    minus_u = tuple(-a for a in u)
    assert tuple(map(sum, zip(u, v, w))) == (0,) * 6
    for flux, index, zero_faces in ((u, 0, 7), (minus_u, 0, 7), (v, 0, 3), (w, 3, 0)):
        a, b, c, d, e, f = flux
        assert a*f - b*e + c*d == index
        faces = (*flux, -a-b-c, a-d-e, b+d-f, c+e+f)
        assert faces.count(0) == zero_faces and max(map(abs, faces)) < 169
    coefficient = F(SHORT_LINES - 9, 276)
    assert coefficient > 0
    assert SHORT_LINES == 5 * (1 + 16 * coefficient) + 4 * (1 + 49 * coefficient)
    print(f"Geometry: {SHORT_LINES} short lines, flavor rank {SHORT_LINES + 2}")
    print(f"Charged Dirac multiplets: Q={COPIES}, U=0, D={COPIES}, L=4, E=4")
    print("Per weight: 3 positive chiral zero modes, 0 negative")
    print("Haar area of the retunable band:", area.str(15))


def verify_crossing(pair_count, matter, rows, t, bounds):
    ball = pair_count["ball"]
    mu0 = pair_count["MU0"]
    t0_low, t0_high, v0_low, v0_high = bounds
    h_low, h_high = map(ball, H)
    z_low, z_high = map(ball, Z)
    m_low, m_high = map(ball, MASS)
    pt, pv = rows

    def quark(h, z):
        wq = -(-z / ENERGY).log1p()
        wd = -(-(z + h) / ENERGY).log1p()
        return tuple(COPIES * (ball(row[0]) * wq + ball(row[2]) * wd)
                     for row in (pt, pv, tuple(beta[2] for beta in matter)))

    def lepton(h, m):
        m2 = m**2
        h2 = h**2
        wl = t - ((m2 + h2 - mu0**2) / mu0**2).log1p() / 2
        # E-L is evaluated directly to avoid subtracting two long exposures.
        difference = -(3 * h2 / (m2 + h2)).log1p() / 2
        return (LEPTON_LINES * ball(pt[4]) * difference,
                LEPTON_LINES * (wl + ball(pv[4]) * difference))

    assert 8 * (ENERGY - Z[1]) > 12 * H[1]
    assert 46 * (ENERGY - Z[1]) > 90 * H[1]
    assert 48 * MASS[0]**2 > 84 * H[1]**2
    low_z_face = t + quark(h_low, z_low)[0] + lepton(h_high, m_low)[0] - t0_high
    high_z_face = t + quark(h_high, z_high)[0] + lepton(h_low, m_high)[0] - t0_low
    low_m_face = quark(h_high, z_low)[1] + lepton(h_low, m_low)[1] - v0_high
    high_m_face = quark(h_low, z_high)[1] + lepton(h_high, m_high)[1] - v0_low
    assert low_z_face > ball("0.11934") and high_z_face < ball("-0.03053")
    assert low_m_face > ball("0.78496") and high_m_face < ball("-0.88218")
    print("Four one-sided face bounds:",
          low_z_face.lower().str(12), high_z_face.upper().str(12),
          low_m_face.lower().str(12), high_m_face.upper().str(12))

    pi = arb.pi()
    g3 = pair_count["CENTER"][2]
    width3 = pair_count["WIDTH"][2]
    b3 = ball(pair_count["SM"][2])

    def inverse3(g, exposure3):
        return (8 * pi**2 / ball(g)**2 - b3 * t - exposure3) / (2 * pi)

    low_inverse = inverse3(g3 + width3, quark(h_high, z_high)[2])
    high_inverse = inverse3(g3 - width3, quark(h_low, z_low)[2])
    assert low_inverse > ball("21.63") and high_inverse < ball("22.08")
    assert quark(h_low, z_low)[2] > 90
    assert -(-z_low / ENERGY).log1p() > ball("1.26e-11")
    assert -(-(z_high + h_high) / ENERGY).log1p() < ball("2.591e-11")
    # Even the same colored fields alone exceed the color budget in finite proper time.
    pt_color_lower = COPIES * (-arb(2)).exp() * arb(2).log()
    color_budget = 8 * pi**2 / ball(g3 - width3)**2 - b3 * t
    assert pt_color_lower > color_budget
    print("Common inverse coupling at the crossing:", "21.63 < A* < 22.08")

    p_t, p_v, *_ = pair_count["projections"]()
    t0, v0 = pair_count["boundary"](pair_count["CENTER"], p_t, p_v)
    h = ball("129.55")
    m_endpoints = tuple(map(F, ("2473.59449452", "2473.59449453")))
    z_enclosures = []
    for m in map(ball, m_endpoints):
        lo, hi = Z
        lt, lv = lepton(h, m)
        for _ in range(64):
            mid = (lo + hi) / 2
            value = t + quark(h, ball(mid))[0] + lt - t0
            assert not value.contains(0)
            if value > 0:
                lo = mid
            else:
                hi = mid
        z_enclosures.append((lo, hi))
        if m < ball(sum(m_endpoints) / 2):
            assert quark(h, ball(lo))[1] + lv > v0
        else:
            assert quark(h, ball(hi))[1] + lv < v0
    z_range = (z_enclosures[0][0], z_enclosures[1][1])
    assert F("128.1723622677") < z_range[0] < z_range[1] < F("128.1723622678")
    assert inverse3(g3, quark(h, ball(z_range[1]))[2]) > ball("21.8185283412")
    assert inverse3(g3, quark(h, ball(z_range[0]))[2]) < ball("21.8185283414")
    print("Center at h=129.55: 128.1723622677 < z < 128.1723622678")
    print("2473.59449452 < m < 2473.59449453; 21.8185283412 < A* < 21.8185283414")


def main():
    ctx.prec = 256
    ctx.threads = 1
    sources = dict(SOURCE_HASHES)
    native = run_path(str(HERE / NATIVE))
    sources.update(native["SOURCE_HASHES"])
    for name, digest in sources.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    pair_count = run_path(str(HERE / PAIR_COUNT))
    ball = pair_count["ball"]
    p_t, p_v, pt, pv, _ = pair_count["projections"]()
    assert tuple(21*v for v in pt) == (-12, 8, 4, -4, 4)
    assert tuple(21*v for v in pv) == (90, -67, -44, 44, -23)
    assert pt[3] + pt[4] == 0 and pv[3] + pv[4] == 1
    dimensions = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    matter = [tuple(F(4, 3) * a for a in pair_count["trace"](q, *dim))
              for (_, q, _), dim in zip(native["FIELDS"][:5], dimensions)]
    assert tuple(beta[1] for beta in matter) == (2, 0, 0, F(2, 3), 0)
    assert tuple(beta[2] for beta in matter) == (F(4, 3), F(2, 3), F(2, 3), 0, 0)
    g, widths = pair_count["CENTER"], pair_count["WIDTH"]
    bounds = tuple(map(ball, ("16.26339", "16.45117", "89.89444", "92.22788")))
    t0_low, t0_high, v0_low, v0_high = bounds
    for signs in product((-1, 1), repeat=3):
        corner = tuple(center + sign * width for center, sign, width in zip(g, signs, widths))
        t0, v0 = pair_count["boundary"](corner, p_t, p_v)
        assert t0_low < t0 < t0_high and v0_low < v0 < v0_high
    t = arb(ENERGY // pair_count["MU0"]).log()
    verify_lower_bound(t, t0_high, g[1] - widths[1], pair_count)
    verify_geometry(native, pair_count)
    verify_crossing(pair_count, matter, (pt, pv), t, bounds)


if __name__ == "__main__":
    main()
