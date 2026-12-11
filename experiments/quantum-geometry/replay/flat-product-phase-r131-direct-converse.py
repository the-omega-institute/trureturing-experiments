#!/usr/bin/env python3
"""Check the pinned 52.363 ppm converse and optionally its affine lift."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb
from operator import mul
from pathlib import Path
from runpy import run_path
import json
import re

HERE = Path(__file__).resolve().parent
PREFIX = "flat-product-phase-"
CAPTURE = HERE / "phase-r125-captures" / "5236300000.txt"
CAPTURE_SHA = "e8f7c72b95d01cca7243188acad89280b8cf297da6cc6b881c276627f7b66c50"
SOURCES = {
    "r125-reference.cpp": "ee3c9eb867a1c2d16d0ea6228fb03cae0371f35c9bf59d5f3345599a39a7218f",
    "r125-converse.py": "362b24a20c2eb7159b2fc559016590f12d01db09644426ce5df03d85cf6385f5",
    "r119-exclusion.py": "ee67f96fc87fbaa1062fe0c68ba0ad654664f4ff622aa04d3e2c3b2977b52e6a",
    "structural-converse.py": "6034b8412e929d5a3a9241942e37878288c22fed96766079df3eb44c5b206500",
}
UNITS, DEN, GRID = 5_236_300_000, 10**14, 2**48
RADIUS = F(UNITS, DEN)
ALLOWANCE = F(128 + 277*32, GRID)
LIFTED_RADIUS = F(5_236_218_271, DEN)
LIFTED_FLOOR = F(5_000_000_000_001, DEN)


def authenticated(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return data


def check_capture(data, routing, menu):
    route, weights, header, terminal, *rows = data.decode("ascii").splitlines()
    assert route == f"routing_floor={routing['routing_dyadic_units']}"
    assert weights == f"weak_floor={menu['weak_floor']} strong_floor={menu['strong_floor']}"
    high = 7*(4*DEN//125)
    assert header == (
        f"selective=1 high={high-UNITS},{high-UNITS},{high-2*UNITS} denominator={4*DEN} "
        f"grid={GRID} caps=17,17,17,17,17,22 states=104472312 impossible_geometry_states=721"
    )
    assert terminal == "two_shot=1 last_z=1 improvement_count=5836963"
    horizons = (50, 100, 150, 200, 250, 278, 279)
    assert len(rows) == 2*len(horizons)
    for horizon, diagnostic, row in zip(horizons, rows[::2], rows[1::2]):
        count = re.fullmatch(r"strict_shared_improved=(\d+)", diagnostic)
        assert count and 0 <= int(count[1]) <= 104472312
        fields = re.fullmatch(
            r"h=(\d+) root_floor=(\d+) risk_grid_numerator_ceiling=(\d+) "
            r"root_hex=(0x([01])\.([0-9a-f]+)p([-+]\d+))", row
        )
        assert fields and int(fields[1]) == horizon
        _, floor, complement, root_hex, whole, mantissa, exponent = fields.groups()
        root = F(int(whole+mantissa, 16), 16**len(mantissa))*F(2)**int(exponent)
        assert 0 <= root <= 1 and root*GRID//1 == int(floor) == GRID-int(complement)
    assert root_hex == "0x1.cccccc43c194dp-1"
    return root_hex, root


def check_lifted_rows(reference, routing):
    anchor, radius = RADIUS, LIFTED_RADIUS
    a, b = reference["A"], reference["B"]
    assert (a, b) == (F(14, 125), F(6, 125))
    assert 0 < radius < anchor < b
    alpha, beta = a-anchor/2, b+anchor/2
    weak = 1-anchor/(alpha-beta)
    blank = b+anchor-weak*beta
    strong = 1-anchor/(2*beta)-anchor*(a+b)/(2*alpha*(alpha-beta))
    high2 = anchor*(a+b)*alpha/(2*beta*(alpha-beta))
    low2 = anchor*(a+b)*beta/(2*alpha*(alpha-beta))
    dyadic = F(routing["routing_dyadic_units"], GRID)
    assert 0 < dyadic <= anchor/(2*alpha) < anchor/(2*beta)
    assert min(weak, blank, strong, high2, low2) > 0
    assert high2/low2 == (alpha/beta)**2
    assert (weak*alpha+blank, weak*beta+blank) == (a-anchor, b+anchor)
    assert (strong*alpha+high2, strong*beta+low2) == (a, b)

    # A non-neutral prefix event changes at most the active edge.
    signed_reports = 0
    for edge, cap in enumerate((17, 17, 17, 17, 17, 22)):
        high, low = (alpha, beta) if edge < 2 else (a-anchor, b+anchor)
        menus = [((high, low, 1),)]
        if edge < 2:
            menus += [((high*(1+d), low*(1+d), 1),) for d in (-dyadic, dyadic)]
            menus += [((weak*high, weak*low, 1), (blank, blank, 0)),
                      ((strong*high, strong*low, 1), (high2, low2, 2))]
        for components, score, mark, report in product(
                menus, range(-cap-1, cap+2), (-1, 1), (-1, 1)):
            disclosed = abs(score) == cap+1
            if disclosed and score != mark*(cap+1):
                continue
            agree = mark == report
            nominal = a if agree else b
            source = sum(u if agree else l for u, l, _ in components)
            target = nominal + radius/anchor*(source-nominal)
            assert source > 0 and target > 0
            total = 0
            for u, l, steps in components:
                mass = u if agree else l
                dest = score+steps*report
                events = ((score if disclosed else dest, mass),)
                if not disclosed and abs(dest) > cap:
                    distance = cap-abs(score)
                    clipped = l*(high/low)**distance
                    assert 0 <= distance < steps and 0 < clipped <= u
                    events = ((score+distance*report, clipped if agree else l),
                              (report*(cap+1), u-clipped if agree else F(0)))
                assert sum(m for _, m in events) == mass
                for successor, m in events:
                    scaled = m*target/source
                    assert scaled >= 0 and (scaled > 0) == (m > 0)
                    assert not scaled or abs(successor) <= cap or successor == mark*(cap+1)
                    total += scaled
            assert total == target
            signed_reports += 1

    # Check complete fine marginals and the common group decoder.
    def check_grouped(p, q, donor, sizes):
        assert sum(p) == sum(q) == 1 and min(q) >= b-anchor
        target = reference["transport_row"](p, q, radius/anchor)
        assert min(target) > 0 and sum(target) == 1
        fine_p = [mass/size for mass, size in zip(p, sizes) for _ in range(size)]
        fine_target = [mass/size for mass, size in zip(target, sizes) for _ in range(size)]
        assert len(fine_p) == 25
        assert reference["tv"](fine_p, fine_target) == radius/anchor*reference["tv"](p, q) <= radius
        down = tuple(max(x-y, 0)/anchor for x,y in zip(p,q))
        up = tuple(max(y-x, 0)/anchor for x,y in zip(p,q))
        moved = sum(down)
        assert moved == sum(up) <= 1
        center = tuple((x-donor*d-b*u)/(1-moved*(donor+b)) for x,d,u in zip(p,down,up))
        decoder = (tuple(d+(1-moved)*c for d,c in zip(down,center)),
                   tuple(u+(1-moved)*c for u,c in zip(up,center)), center)
        assert all(min(row) >= 0 and sum(row) == 1 for row in decoder)
        for t, expected in ((anchor,q), (radius,target)):
            pmf = (donor-t,b+t,1-donor-b)
            assert tuple(sum(map(mul, pmf, row)) for row in zip(*decoder)) == expected

    prefix_rows = terminal_rows = 0
    for k in (0, 1, 2):
        neutral = 1-k*(a+b)
        p = (a,b)*k+(neutral,)
        sizes = (2,)*(2*k)+(25-4*k,)
        prefix = (
            (p,), ((a-anchor,b+anchor,neutral),),
            tuple((alpha*(1+d),beta*(1+d),alpha*(1-d),beta*(1-d),neutral)
                  for d in (-dyadic,dyadic))
            + ((a-anchor,b+anchor,a,b,neutral),(a,b,a-anchor,b+anchor,neutral)),
        )[k]
        for q in prefix:
            assert all((x >= a if x > y else x >= b) for x,y in zip(p,q))
            check_grouped(p, q, a, sizes)
            prefix_rows += 1
        balanced = tuple(x + (0 if j == 2*k else (-1 if j%2 == 0 else 1)*anchor/k)
                         for j,x in enumerate(p))
        transports = (tuple(x+anchor*((j == dst)-(j == src)) for j, x in enumerate(p))
                      for src, dst in product(range(len(p)), repeat=2))
        for q in (p, balanced, *transports):
            check_grouped(p, q, b, sizes)
            terminal_rows += 1
    assert (signed_reports, prefix_rows, terminal_rows) == (2056, 6, 41)
    excess = (a+b)*(anchor-radius)/(a-anchor)
    assert (a-radius)*(a-b-2*anchor)/(a-anchor) == a-b-2*radius-excess
    assert excess > 0
    return dict(local_signed_report_successor_rows=signed_reports,
                complete_prefix_grouped_templates=prefix_rows,
                complete_endgame_grouped_generators=terminal_rows,
                anchor_route_d=str(dyadic), z_cap_excess=str(excess))


def lifted_comparison(risk_lower, a, b):
    def source(donor, radius):
        scaled = tuple(DEN*x for x in (donor-radius, b+radius, 1-donor-b))
        assert all(x.denominator == 1 for x in scaled)
        return tuple(map(int, scaled))

    pre_p, pre_r = (source(a, t) for t in (RADIUS, LIFTED_RADIUS))
    end_p, end_r = (source(b, t) for t in (RADIUS, LIFTED_RADIUS))
    assert all(sum(row) == DEN and min(row) > 0 for row in (pre_p,pre_r,end_p,end_r))
    theta = F(pre_p[0], pre_r[0])**27 * F(pre_p[1], pre_r[1])**19

    def counts(n):
        for i in range(n+1):
            for j in range(n-i+1):
                yield i, j, n-i-j, comb(n,i)*comb(n-i,j)

    suffix = []
    for i,j,k,m in counts(2):
        suffix.append((m*end_p[0]**i*end_p[1]**j*end_p[2]**k,
                       m*end_r[0]**i*end_r[1]**j*end_r[2]**k))
    p_pow, r_pow = (tuple(tuple(x**k for k in range(278)) for x in row)
                    for row in (pre_p,pre_r))
    p_tail = r_tail = total = strict = ties = 0
    for i,j,k,m in counts(277):
        p = m*p_pow[0][i]*p_pow[1][j]*p_pow[2][k]
        r = m*r_pow[0][i]*r_pow[1][j]*r_pow[2][k]
        lhs, rhs = p*theta.denominator, r*theta.numerator
        for u, v in suffix:
            difference = lhs*u-rhs*v
            total += 1
            ties += difference == 0
            if difference > 0:
                strict += 1
                p_tail += p*u
                r_tail += r*v
    assert (total, strict, ties) == (232686, 153923, 3)
    p_mass, r_mass = F(p_tail,DEN**279), F(r_tail,DEN**279)
    excess = p_mass-theta*r_mass
    gap = risk_lower-theta*LIFTED_FLOOR-excess

    def enclosure(x):
        scale = 10**20
        lo = (x*scale)//1
        return [lo, lo+1, scale]

    def digest(x):
        return sha256(x.to_bytes((x.bit_length()+7)//8,"big")).hexdigest()

    assert 0 < gap and enclosure(gap) == [6154576, 6154577, 10**20]
    return dict(radius_raw=str(LIFTED_RADIUS), floor_tested=str(LIFTED_FLOOR),
                cutoff_counts=[27,19,2], theta=str(theta), lattice_cells=total,
                strict_tail_cells=strict, ties=ties, common_one_step_denominator=DEN,
                common_denominator_power=279,
                strict_tail_numerator_sha256=[digest(p_tail),digest(r_tail)],
                P_tail_interval=enclosure(p_mass), R_tail_interval=enclosure(r_mass),
                positive_part_interval=enclosure(excess), gap_interval=enclosure(gap),
                gap_numerator_sign=1, gap_numerator_sha256=digest(gap.numerator),
                gap_denominator_sha256=digest(gap.denominator))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--lifted", action="store_true", help="also certify 52.36218271 ppm")
    args = parser.parse_args()
    for suffix, digest in SOURCES.items():
        authenticated(HERE / (PREFIX+suffix), digest)
    endgame = run_path(str(HERE / (PREFIX+"r119-exclusion.py")))
    for suffix, digest in endgame["SOURCES"].items():
        authenticated(HERE / (PREFIX+suffix), digest)
    structural = run_path(str(HERE / (PREFIX+"structural-converse.py")))
    reference = run_path(str(HERE / (PREFIX+"r125-converse.py")))
    born = structural["check_born"]()
    routing = structural["check_routing"](RADIUS)
    menu = reference["check_menu"](RADIUS, "two_increment")
    assert (menu["exact_augmented_rows"], menu["posterior_decoder_checks"]) == (3200, 27520)
    endgame["check_error_budget"](RADIUS)
    assert 52*F(1, 2**53) < F(2, GRID) and 9+2 < 32
    assert ALLOWANCE == F(281, 8796093022208) < F(1, 100)

    root_hex, root = check_capture(authenticated(CAPTURE, CAPTURE_SHA), routing, menu)
    risk_lower = (1-root-ALLOWANCE)/2
    margin = risk_lower-F(1, 20)
    assert risk_lower == F(900720068887219, 18014398509481984)
    assert margin == F(717065599, 90071992547409920) > 0
    result = dict(
        radius=str(RADIUS), ppm="52.363", paid_cap_excluded=279,
        capture_sha256=CAPTURE_SHA, root_hex=root_hex, root_exact=str(root),
        reliability_allowance=str(ALLOWANCE), risk_lower=str(risk_lower),
        strict_margin=str(margin), born=born, routing=routing, menu=menu,
    )
    if args.lifted:
        result["lifted_rows"] = check_lifted_rows(reference, routing)
        result["lifted_endpoint"] = lifted_comparison(risk_lower, reference["A"], reference["B"])
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
