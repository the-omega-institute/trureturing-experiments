#!/usr/bin/env python3
"""Directed replay of the positive sharp-threshold high-window bounds."""

from ast import Assign, Name, literal_eval, parse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
RANK_FIVE = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    f"{RANK_FIVE}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{RANK_FIVE}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-relative-dirac-boundary-scheme.md":
        "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    "ch39-light-bulk-higgs-native-short-gap.md":
        "b396705954737c56ad92fd4fa9554be7397802946c4dd838a24e587387f727de",
    "ch39-light-higgs-minimal-lepton-pair-count.md":
        "1b36876b162a967a822207bc3cb45144a334d83a74c97c9f6177442f474ac522",
    "ch39-six-short-pairs-bulk-higgs-gauge-witness.py":
        "86fc1a905aa5cbab8d205a2c1067e7073b94b05f51d5a0ce8a3b839daf44c74d",
    "ch39-six-short-pairs-bulk-higgs-gauge-witness.md":
        "f9393dffae835c7181d781a705b412e8d075bc564db2d9bdf49f5abd43b775a4",
}
MU0, LOW, HIGH, H = 10**3, 10**13, 10**17, 130
G_CENTER = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
G_WIDTH = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
SM = (F(41, 10), -F(19, 6), F(-7))
P = (5, -9, 4)
V = tuple(F(value, 84) for value in (-115, 333, -218))
RHO = F(9999, 10000)


def ball(value):
    number = F(value)
    return arb(number.numerator) / number.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def traced_fields():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    tree = parse((HERE / f"{RANK_FIVE}.py").read_text(encoding="utf-8"))
    fields, = (
        literal_eval(node.value) for node in tree.body if isinstance(node, Assign)
        and any(isinstance(target, Name) and target.id == "FIELDS" for target in node.targets)
    )
    assert tuple(name for name, _, _ in fields) == ("Q", "U", "D", "L", "E", "N")
    dimensions = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1), (1, 1))
    beta = tuple(
        (F(q*q*color*weak, 45),
         F(2*color, 3) if weak == 2 else F(0),
         F(2*weak, 3) if color == 3 else F(0))
        for (_, q, _), (color, weak) in zip(fields, dimensions, strict=True)
    )
    lepton = tuple(x + y for x, y in zip(beta[3], beta[4], strict=True))
    assert tuple(map(sum, zip(*beta))) == (F(8, 3),) * 3
    assert lepton == (F(6, 5), F(2, 3), 0)
    assert sum(P) == dot(P, lepton) == 0 and dot(P, SM) == 21
    assert tuple(dot(P, row) for row in beta) == (-12, 8, 4, -4, 4, 0)
    assert sum(V) == dot(V, SM) == 0 and dot(V, lepton) == 1
    assert tuple(row[1] for row in beta) == (2, 0, 0, F(2, 3), 0, 0)
    return tuple(q * sign for _, q, sign in fields[:5]), beta


def distance(value):
    part = value % 1
    return min(part, 1 - part)


def check_geometry(charges):
    assert charges == (1, 4, -2, -3, -6)
    assert (charges[1] - charges[0], charges[2] - charges[0],
            charges[4] - charges[3]) == (3, -3, -3)
    residue_table = set()
    for k, spin in product((1, 2), product((F(0), F(1, 2)), repeat=4)):
        first, second = spin[2:]
        assert all((2 * value).denominator == 1 for value in spin)
        gap = distance(first - second - F(5*k, 3))
        assert gap >= F(1, 6)
        residue_table.add((k, first, second))
    assert len(residue_table) == 8
    spacing_error = F(H, 10*LOW)
    native_gap = F(1, 6) - F(5, 3)*spacing_error
    assert native_gap > 0 and native_gap**2 > 2*(F(1, 10) + spacing_error)**2
    assert 2*(F(1, 3) - F(4, 3)*spacing_error)**2 > (F(1, 5) + 2*spacing_error)**2
    assert arb.pi()**2 < 12
    assert F(1, 10) + F(14, 3)*spacing_error < F(1, 2)
    assert RHO*LOW - F(7*H, 3) > MU0

    offsets = tuple(F(q - charges[0], 3) for q in charges)
    weights = (12, -8, -4, 4, -4)
    assert offsets == (0, 1, -1, -F(4, 3), -F(7, 3))
    assert sum(weights) == dot(weights, offsets) == 0
    knots = sorted(offsets)
    hinge = tuple(dot(weights, [max(x-knot, 0) for x in offsets]) for knot in knots)
    assert hinge == (0, -4, -4, -8, 0)
    assert -dot(weights, tuple(x*x for x in offsets))/2 == F(40, 3)
    print("five Dirac traces, 16 spin structures, mod-3 gaps and hinge signs certified")


def inverse_boundary(couplings):
    return tuple(8*arb.pi()**2 / ball(g)**2 for g in couplings)


def check_bounds(mu_floor, h_cap):
    t_floor = ball(F(mu_floor, MU0)).log()
    t_high = ball(F(HIGH, MU0)).log()
    u = ball(F(h_cap, mu_floor))
    delta0 = (1 + ball(F(h_cap, MU0))).log()
    # d/dX2 of the combined numerator below is 9 - 6*delta0/t, positive.
    assert 9 > 6*delta0/t_floor
    favorable = (
        G_CENTER[0] - G_WIDTH[0], G_CENTER[1] + G_WIDTH[1], G_CENTER[2] - G_WIDTH[2]
    )
    boundary = inverse_boundary(favorable)
    largest_weak = inverse_boundary((G_CENTER[1]-G_WIDTH[1],))[0] - ball(SM[1])*t_high
    assert largest_weak < ball("296.008804")
    weak_at_floor = boundary[1] - ball(SM[1])*t_floor
    residual = 21*t_floor - dot(P, boundary) - 6*delta0*weak_at_floor/t_floor
    assert residual > 0
    basic = residual/(16*u)
    q_max = -(1-u).log()
    endpoint_slope_min = (delta0-q_max)/t_high
    assert 0 < endpoint_slope_min < 1
    endpoint = residual*(1-u)/(16*u*(1-endpoint_slope_min))
    low_line_charge = 24*u*largest_weak/(-ball(RHO).log())
    remainder = residual - low_line_charge
    nonzero_rate = 4*u/ball(RHO) + 6*(u/(ball(RHO)-u))**2
    zero_rate = ball(F(40, 3))*(u/(ball(RHO)-7*u/3))**2
    assert remainder > 0
    return basic, endpoint, remainder/nonzero_rate, remainder/zero_rate


def check_small_witness():
    # Three copies of each of the two lepton lines with winding 26.
    winding = 26
    central = inverse_boundary(G_CENTER)
    kl = 3*arb(winding*winding-1).log()
    ke = 3*arb(winding*winding-4).log()
    d12 = central[0] - central[1]
    d23 = central[1] - central[2]
    t = (5*d12 - 4*d23 + 4*(ke-kl))/21
    s = 47*t/24 - d23/4 - kl/6
    mu, h = MU0*t.exp(), MU0*s.exp()
    assert ball("12665753268.28") < mu < ball("12665753268.30") < LOW
    assert ball("124.5586378842") < h < ball("124.5586378844") < H
    assert MU0 < (winding-2)*h < (winding+2)*h < mu
    assert ball("29.44018") < (central[2]+7*t)/(2*arb.pi()) < ball("29.44019")
    print("winding 26: crossing =", mu.str(16), "GeV; h =", h.str(15), "GeV")


def check_large_witness(charges, beta):
    mu, kk, h = 10**14, 10**16, 100
    pairs = 48*10**12
    central = inverse_boundary(G_CENTER)
    t = ball(F(mu, MU0)).log()
    z_left, z_right = ball("99.05"), ball("99.08")
    m_left, m_right = arb(30000), arb(40000)
    assert 0 < z_left < z_right < h and MU0 < mu - z_right - h
    phi = arb(2).sqrt()*kk
    assert (1 + h/phi)/3 < ball("0.334")
    assert ball(F(mu+5*h, kk)) + m_right/kk < ball("0.011")
    assert F(1, 3) - F(11, 1000) > F(mu, kk)
    # Fractional coefficients of e for the positive/negative quark
    # pair, and for both kinds of lepton pairs, at h/phi = 0.
    assert tuple(distance(F(q-1, 3)) == 0 for q in charges) == (
        True, True, True, False, False
    )
    assert all(distance(F(q+1, 3)) == F(1, 3) for q in charges)
    assert tuple(distance(F(q, 3)) == 0 for q in charges) == (
        False, False, False, True, True
    )
    assert F(1, 2)**2 > 2*F(mu, kk)**2  # native short line: angle sum x+y
    # Native long line: y = (1/2-d)/2; the second free angle is 1/2+y.
    d = (1 + h/phi)/3
    y = (ball(F(1, 2))-d)/2
    assert 0 < y < ball(F(1, 2))
    assert (ball(F(1, 2))-y)**2 / 6 > ball(F(mu, kk)**2)

    def exposure(mass):
        return (mu/mass).log()

    def weighted_quarks(z, weight):
        return pairs*(weight[0]*exposure(mu-z) + weight[2]*exposure(mu-z-h))

    def p_leptons(m):
        pair_split = ((m*m+h*h)/(m*m+4*h*h)).log()/2
        near_split = (ball(F(mu-h, mu-2*h))).log()
        return 4*(4*pair_split + near_split)

    p_weights = tuple(ball(dot(P, row)) for row in beta)
    v_weights = tuple(ball(dot(V, row)) for row in beta)
    p_target = dot(P, central)
    z_box = z_left.union(z_right)
    assert p_weights[0]/(mu-z_box) + p_weights[2]/(mu-z_box-h) < 0
    assert v_weights[0]/(mu-z_box) + v_weights[2]/(mu-z_box-h) > 0
    # The deep lepton p projection increases with m by its displayed log ratio.
    p_lepton_box = p_leptons(m_left).union(p_leptons(m_right))
    assert 21*t + weighted_quarks(z_left, p_weights) + p_lepton_box > p_target
    assert 21*t + weighted_quarks(z_right, p_weights) + p_lepton_box < p_target

    def v_leptons(m):
        l_mass = (m*m+h*h).sqrt()
        e_mass = (m*m+4*h*h).sqrt()
        return (v_weights[3]*(4*exposure(l_mass) + exposure(arb(mu-h)))
                + v_weights[4]*(4*exposure(e_mass) + exposure(arb(mu-2*h))))

    v_target = dot(tuple(map(ball, V)), central)
    assert weighted_quarks(z_left, v_weights) + v_leptons(m_left) > v_target + ball("0.21")
    assert weighted_quarks(z_right, v_weights) + v_leptons(m_right) < v_target - ball("0.90")
    color = tuple(ball(row[2]) for row in beta)
    inverse = (central[2] + 7*t - weighted_quarks(z_right, color))/(2*arb.pi())
    assert inverse > 19
    print(f"large witness: {2*pairs+7} total short lines, mu={mu}, M={kk}, h={h}")
    print("large witness: both projected face signs, A_* > 19 and five active LE lines")


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to execute the certificate")
    ctx.prec, ctx.threads = 192, 1
    charges, beta = traced_fields()
    check_geometry(charges)
    for floor, h_cap, lower_bounds in (
        (LOW, H, ("6.22939e11", "6.25e11", "2.49149e12", "5.74786e22")),
        (10**14, H, ("8.58110e12", "8.60e12", "3.43209e13", "7.91784e24")),
        (10**14, 100, ("1.12646e13", "1.129e13", "4.50540e13", "1.35121e25")),
        (HIGH, H, ("1.56131e16", "1.567e16", "6.24462e16", "1.44063e31")),
    ):
        bounds = check_bounds(floor, h_cap)
        for bound, claimed in zip(bounds, lower_bounds, strict=True):
            assert bound > ball(claimed), (floor, h_cap, bound, claimed)
        print(f"mu >= {floor}, h <= {h_cap}: N >", *lower_bounds,
              "(chord, endpoint, k mod 3 nonzero, k mod 3 zero)")
    check_small_witness()
    check_large_witness(charges, beta)


if __name__ == "__main__":
    main()
