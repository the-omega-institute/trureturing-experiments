#!/usr/bin/env python3
"""Check the 52.384866 ppm full-history converse and replay its native anchor."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json
import os
import re
import subprocess

HERE = Path(__file__).resolve().parent
PREFIX_NAME = "flat-product-phase-"
CAPTURE = HERE / "phase-r125-captures" / "5240000000.txt"
SOURCE = HERE / (PREFIX_NAME + "r125-reference.cpp")
SOURCE_SHA = "ee3c9eb867a1c2d16d0ea6228fb03cae0371f35c9bf59d5f3345599a39a7218f"
CAPTURE_SHA = "6a2ff3145388876fd60e1b168a753520fc6005471e0619657f1e88bf8da9f0bd"
A, B = F(14, 125), F(6, 125)
S, THRESHOLD = A + B, F(1, 20)
UNITS, DEN, Q, PREFIX = 5_240_000_000, 10**14, 2**48, 277
ANCHOR = F(UNITS, DEN)
TARGET_PPM = "52.384866"
RISK_FLOOR = THRESHOLD + F(1, 10**10)
cap = 17
fixtures = tuple(product((-1, 1), repeat=4))


def marks(f):
    x,y,c,z = f
    return x,y,x*c,y*c,c,z

def local_dual(r):
    checks, strict_edges = 0, 0
    for setting in ((0,1),(2,),(3,),(4,),(5,)):
        k = len(setting)
        alpha, beta = A-r/k, B+r/k
        assert k*(beta*A-alpha*B) == r*S
        edge_alphabet = tuple(product(range(6), (-1,1)))
        def involution(f):
            x,y,c,z = f
            if k == 2:
                return -x,-y,c,z
            if setting == (5,):
                return x,y,c,-z
            return x,y,-c,z
        def ray(t, f):
            if t is None:
                return F(1)
            edge, sign = t
            aa,bb = (A-r/2,B+r/2) if edge <= 1 else (A-r,B+r)
            return aa if marks(f)[edge] == sign else bb
        for e,s in product(setting, (-1,1)):
            equality = []
            for latent in (None,)+edge_alphabet:
                gaps = []
                for f in fixtures:
                    if marks(f)[e] != s:
                        continue
                    h = involution(f)
                    assert marks(h)[e] == -s and involution(h) == f
                    slack = alpha*ray(latent,h)-beta*ray(latent,f)
                    assert slack >= 0
                    gaps.append(slack)
                    checks += 1
                if not any(gaps):
                    equality.append(latent)
                else:
                    strict_edges += 1
            assert equality == [(e,s)]
    return dict(ratio_slacks_checked=checks, excluded_group_to_ray_edges=strict_edges)

def check_menu(r, split):
    a,b = A-r/2,B+r/2
    weak = 1-r/(a-b)
    blank = B+r-weak*b
    assert weak*a+blank == A-r and weak*b+blank == B+r
    if split == 'disclose':
        strong = B/b
        certain = A-strong*a
        pair_h = pair_l = 0
        assert certain == r*S/(2*b) and strong*b == B
    else:
        strong = 1-r/(2*b)-r*S/(2*a*(a-b))
        certain = 0
        pair_h = r*S*a/(2*b*(a-b))
        pair_l = r*S*b/(2*a*(a-b))
        assert pair_h/pair_l == (a/b)**2
        assert strong*a+pair_h == A and strong*b+pair_l == B
    assert min(weak, blank, strong, certain, pair_h, pair_l) >= 0
    sample_scores = (-18,-17,-16,-15,-1,0,1,15,16,17,18)
    transitions, posterior_checks = 0, 0
    neutral = ('neutral',)
    stay = ('stay',)
    for scores in product(sample_scores, repeat=2):
        compatible = [f for f in fixtures if all(abs(v)!=cap+1 or v*marks(f)[i]>0
                                                   for i,v in enumerate(scores))]
        for weak_edge in range(2):
            grouped_by_fixture = {}
            for f in compatible:
                ms=marks(f)
                n=1-2*S
                events=[(stay,neutral,n)]
                nominal={neutral:n}
                expected={neutral:n}
                for e,s in product(range(2),(-1,1)):
                    signed = scores[e]
                    agree = ms[e] == s
                    label=(e,s)
                    nominal[label] = A if agree else B
                    expected[label] = nominal[label]
                    if e == weak_edge:
                        expected[label] = A-r if agree else B+r
                    if abs(signed) == cap+1:
                        events.append((stay,label,expected[label]))
                        continue
                    scale = weak if e == weak_edge else strong
                    if abs(signed+s) <= cap:
                        events.append(((e,signed+s),label,scale*(a if agree else b)))
                    else:
                        events.extend([(stay,label,scale*b),((e,s*(cap+1)),label,scale*(a-b)*agree)])
                    if e == weak_edge:
                        events.append((stay,label,blank))
                    elif split == 'disclose':
                        events.append(((e,s*(cap+1)),label,certain*agree))
                    else:
                        target = signed+2*s
                        if abs(target)<=cap:
                            events.append(((e,target),label,pair_h if agree else pair_l))
                        elif abs(target)==cap+1:
                            middle = pair_l*a/b if agree else pair_l
                            events.extend([((e,s*cap),label,middle),
                                           ((e,s*(cap+1)),label,(pair_h-pair_l*a/b)*agree)])
                        else:
                            events.extend([(stay,label,pair_l),((e,s*(cap+1)),label,(pair_h-pair_l)*agree)])
                assert all(w>=0 for _,_,w in events)
                assert sum(w for _,_,w in events)==1
                assert all(expected[g]==sum(w for _,raw,w in events if raw==g) for g in expected)
                assert sum(abs(expected[g]-nominal[g]) for g in expected)==2*r
                grouped_by_fixture[f]=events
                transitions+=1
            event_labels = {(ev,lbl) for v in grouped_by_fixture.values() for ev,lbl,w in v}
            for ev,lbl in event_labels:
                ratios=set()
                for f,events in grouped_by_fixture.items():
                    likelihood=sum(w for k,l,w in events if (k,l)==(ev,lbl))
                    if ev==stay:
                        ratio=F(1)
                    else:
                        e,dest=ev
                        mark=marks(f)[e]
                        if abs(dest)==cap+1:
                            ratio=F(int(mark*dest>0))
                        else:
                            ratio=(a/b)**(((dest-scores[e])*mark+abs(dest-scores[e]))//2)
                    if not ratio:
                        assert likelihood == 0
                    else:
                        ratios.add(likelihood/ratio)
                    posterior_checks+=1
                assert len(ratios)<=1, (ev,lbl,scores,ratios)
    return dict(exact_augmented_rows=transitions, posterior_decoder_checks=posterior_checks,
                weak_floor=int(weak*Q),strong_floor=int(strong*Q),weak=str(weak),strong=str(strong))


def transport_row(nominal, reference, factor):
    return tuple(p + factor * (q - p) for p, q in zip(nominal, reference))


def tv(left, right):
    return sum(abs(p - q) for p, q in zip(left, right)) / 2


def row_audit(anchor, radius, prefix_c, terminal_c, include_full_allocation):
    d = F(int(Q * anchor / (2 * A - anchor)), Q)
    delta = anchor - radius
    factor = radius / anchor
    a0, b0 = A - anchor / 2, B + anchor / 2
    a, b = A - radius / 2, B + radius / 2
    shared = [(a0 * (1 + s), b0 * (1 + s), a0 * (1 - s), b0 * (1 - s)) for s in (-d, d)]
    if include_full_allocation:
        shared += [(A-anchor, B+anchor, A, B), (A, B, A-anchor, B+anchor)]
    gaps = [max(b * row[i] - a * row[i+1] for i in (0, 2)) for row in
            [transport_row((A, B, A, B), q, factor) for q in shared]]
    assert all(x > 0 for x in gaps)
    for gap in gaps[:2]:
        assert gap == factor * d * delta * (A + B) / 2
    if include_full_allocation:
        assert gaps[2:] == [radius * (A+B) / 2] * 2
    prefix_cases = [
        ((A, B, 1-A-B), (A-anchor, B+anchor, 1-A-B)),
        ((F(1),), (F(1),)),
    ] + [((A, B, A, B, 1-2*(A+B)), (*q, 1-2*(A+B))) for q in shared]
    terminal_cases = []
    for p in ((A, B, 1-A-B), (A, B, A, B, 1-2*(A+B))):
        for donor, recipient in permutations(range(len(p)), 2):
            q = tuple(pj + anchor * (int(j == recipient)-int(j == donor)) for j, pj in enumerate(p))
            terminal_cases.append((p, q))
    for cases, bound in ((prefix_cases, prefix_c), (terminal_cases, terminal_c)):
        for p, q in cases:
            moved = transport_row(p, q, factor)
            assert sum(p) == sum(q) == sum(moved) == 1
            assert min(*moved, *q) > 0
            assert tv(p, moved) == factor * tv(p, q) <= radius
            assert sum((old-new)**2/new for old, new in zip(q, moved)) <= bound
    return dict(shared_menu_ratio_violations=[str(gap) for gap in gaps],
                prefix_grouped_rows_checked=len(prefix_cases), terminal_extreme_rows_checked=len(terminal_cases))


def transfer(anchor, lower, ppm, risk_floor, includes_two_increment):
    radius = F(ppm) / 10**6
    risk_floor = F(risk_floor)
    delta = anchor - radius
    assert 0 < radius < anchor < B
    prefix_c = delta**2 * (1/(A-radius) + 1/(B+radius))
    terminal_c = delta**2 * (1/(B-radius) + 1/(B+radius))
    x = PREFIX * prefix_c + 2 * terminal_c
    assert 0 < x < 1
    chi_square = x/(1-x)
    gap = (lower-risk_floor)**2 - risk_floor*(1-risk_floor)*chi_square
    assert THRESHOLD < risk_floor < lower < F(1, 2)
    assert gap > 0
    return dict(ppm=ppm, radius=str(radius), anchor_radius=str(anchor), delta=str(delta),
                certified_risk_strictly_above=str(risk_floor), margin_at_least=str(risk_floor-THRESHOLD),
                prefix_conditional_chi_square_bound=str(prefix_c),
                endgame_conditional_chi_square_bound=str(terminal_c),
                path_second_moment_budget=str(x), path_chi_square_bound=str(chi_square),
                squared_inequality_strict_margin=str(gap),
                strict_inequality_integer_numerator=gap.numerator,
                strict_inequality_integer_denominator=gap.denominator,
                **row_audit(anchor, radius, prefix_c, terminal_c, includes_two_increment))


def check_anchor(data, endgame):
    endgame["check_error_budget"](ANCHOR)
    assert (52*F(1, 2**53)) < F(2, Q)
    assert 9 + 2 < 32
    error = F(128 + PREFIX*32, Q)
    assert error < F(1, 100)
    checks = check_menu(ANCHOR, "two_increment")
    assert (checks["exact_augmented_rows"], checks["posterior_decoder_checks"]) == (3200, 27520)
    routing, weights, header, terminal, *rows = data.decode("ascii").splitlines()
    assert routing == f"routing_floor={int(Q*ANCHOR/(2*A-ANCHOR))}"
    assert weights == f"weak_floor={checks['weak_floor']} strong_floor={checks['strong_floor']}"
    hi = 7*(4*DEN//125)
    assert header == (
        f"selective=1 high={hi-UNITS},{hi-UNITS},{hi-2*UNITS} denominator={4*DEN} "
        f"grid={Q} caps=17,17,17,17,17,22 states=104472312 impossible_geometry_states=721"
    )
    assert terminal == "two_shot=1 last_z=1 improvement_count=5836967"
    horizons = (50, 100, 150, 200, 250, 278, 279)
    assert len(rows) == 2*len(horizons)
    for h, diagnostic, row in zip(horizons, rows[::2], rows[1::2]):
        m = re.fullmatch(r"strict_shared_improved=(\d+)", diagnostic)
        assert m and 0 <= int(m[1]) <= 104472312
        m = re.fullmatch(
            r"h=(\d+) root_floor=(\d+) risk_grid_numerator_ceiling=(\d+) "
            r"root_hex=(0x([01])\.([0-9a-f]+)p([-+]\d+))", row
        )
        assert m and int(m[1]) == h
        root = F(int(m[5]+m[6], 16), 16**len(m[6])) * F(2)**int(m[7])
        assert 0 <= root <= 1 and root*Q//1 == int(m[2]) == Q-int(m[3])
    assert m[4] == "0x1.ccccb8995243fp-1"
    lower = (1-root-error)/2
    assert lower == F(900725347874753, 18014398509481984) > RISK_FLOOR
    return lower, dict(radius=str(ANCHOR), units=UNITS, root_hex=m[4],
                       root=str(root), reliability_allowance=str(error),
                       lower_risk=str(lower), exact_menu_checks=checks)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true",
                        help="compile and replay the exact 52.4 ppm reference input")
    args = parser.parse_args()
    endgame = run_path(str(HERE / (PREFIX_NAME + "r119-exclusion.py")))
    authenticated = endgame["authenticated"]
    for name, digest in endgame["SOURCES"].items():
        authenticated(HERE / (PREFIX_NAME + name), digest)
    authenticated(SOURCE, SOURCE_SHA)
    data = authenticated(CAPTURE, CAPTURE_SHA)
    structural = run_path(str(HERE / (PREFIX_NAME + "structural-converse.py")))
    baseline = structural["check_capture"](endgame)
    lower, anchor = check_anchor(data, endgame)
    proof = transfer(ANCHOR, lower, TARGET_PPM, RISK_FLOOR, True)
    target = F(proof["radius"])
    assert target == F(26_192_433, 500_000_000_000)
    off_ray = local_dual(target)
    assert (off_ray["ratio_slacks_checked"], off_ray["excluded_group_to_ray_edges"]) == (1248, 144)
    assert (proof["prefix_grouped_rows_checked"], proof["terminal_extreme_rows_checked"]) == (6, 26)
    result = dict(structural["check_born"](), reference=anchor, transfer=proof,
                  off_ray=off_ray, previous_capture_sha256=baseline["capture_sha256"],
                  reference_capture_sha256=CAPTURE_SHA, native_source_sha256=SOURCE_SHA)
    if args.native:
        with TemporaryDirectory(prefix="phase-r125-") as tmp:
            executable = Path(tmp) / "native"
            subprocess.run(endgame["BUILD"] + [str(SOURCE), "-lcrypto", "-o", str(executable)],
                           cwd=tmp, check=True)
            env = dict(os.environ)
            env.setdefault("OMP_NUM_THREADS", "4")
            env.setdefault("OMP_DYNAMIC", "FALSE")
            fresh = subprocess.check_output([str(executable), str(UNITS)], cwd=tmp, env=env)
            assert fresh == data
        result["fresh_native_capture"] = "byte-identical"
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
