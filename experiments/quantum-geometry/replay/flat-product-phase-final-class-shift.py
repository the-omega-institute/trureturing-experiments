"""Check the final-shot witness and its two smaller-radius transfers."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "flat-product-phase-final-class-shift.cpp"
CAPTURE = HERE / "phase-r115-captures" / "final-class-shift.txt"
PHYSICAL = HERE / "flat-product-phase-product-converse.py"
SOURCE_SHA = "4e5ab8de840cd93717495e538fb4f079a11bf6769cdbec6ad3e3bdf1172b669a"
CAPTURE_SHA = "15c89b5764fb65a4c0f911f081abdd5b424e240315e3ffed60694c9eb97f09f2"
PHYSICAL_SHA = "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397"
A, B = F(14, 125), F(6, 125)
STAY = 1 - 2 * (A + B)
PREFIX, DEN = 278, 10**14
GRID, U = 2**48, F(1, 2**53)
REFERENCE = F(5280912573, DEN)
CLOSER = F(13200601, 250000000000)
TARGET_RADIUS = F(6153, 125000000)
LIMIT = F(1, 20)
CLOSER_LOWER = F("0.050000000010970")
TARGET_LOWER = F("0.049965239689901318")


def check_hash(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"SHA256 mismatch for {path}")


def check_model():
    check_hash(PHYSICAL, PHYSICAL_SHA)
    physical = run_path(str(PHYSICAL))
    physical["check_fixtures_and_bases"]()
    settings = physical["EDGE_SETTINGS"]
    bases = [physical["basis"](i) for i in range(5)]
    cells = rows = 0
    for fixture in physical["FIXTURES"]:
        x, y, c, z = fixture
        marks = dict(zip(physical["REGISTRY"], (x, y, x*c, y*c, c, z)))
        matrix = physical["density"](fixture)
        for i, j in physical["RAW_PORTS"]:
            groups = {}
            for (left, a, u), (right, b, v) in product(bases[i], bases[j]):
                edge = a, b
                key = (edge, -u*v) if settings.get(edge) == (i, j) else None
                nominal = physical["born"](matrix, left, right)
                expected = F(1, 25) if key is None else (
                    A if marks[edge] == key[1] else B
                ) / 2
                assert nominal == expected >= B/2
                groups.setdefault(key, []).append(nominal)
                cells += 1
            k = (len(groups) - 1) // 2
            assert k in (0, 1, 2) and len(groups) == 2*k + 1
            assert len(groups[None]) == 25 - 4*k
            assert sum(map(sum, groups.values())) == 1
            for key, group in groups.items():
                assert all(p == group[0] for p in group)
                assert sum(group) >= B
                if key is not None:
                    assert len(group) == 2
            for radius in (REFERENCE, CLOSER, TARGET_RADIUS):
                assert 0 < radius < B
                fine_change = 0
                for key, group in groups.items():
                    if key is not None:
                        edge, sign = key
                        move = radius / (2*k)
                        assert group[0] - move*sign*marks[edge] > 0
                        fine_change += len(group)*move
                assert fine_change/2 == (radius if k else 0)
            rows += 1
    assert (rows, cells) == (400, 10000)
    print(f"born_rows={rows} fine_cells={cells}")


def reference_lower(capture):
    check_hash(SOURCE, SOURCE_SHA)
    check_hash(capture, CAPTURE_SHA)
    header, *steps = capture.read_text(encoding="ascii").splitlines()
    assert header == (
        "selective=1 high=22394719087427,22394719087427,22389438174854 "
        f"denominator={4*DEN} grid={GRID} caps=17,17,17,17,17,22 "
        "states=104472312 impossible_geometry_states=721"
    )
    line = steps[-1].split()
    assert line == [
        "h=279", "root_floor=253327403852560",
        "risk_grid_numerator_ceiling=28147572858096",
        "root_hex=0x1.ccccc3d64620cp-1",
    ]
    root = F(float.fromhex(line[-1].split("=")[1]))
    assert root * GRID // 1 == 253327403852560
    assert 4*F(1, GRID) + 2*U < F(5, GRID)
    coarse = F(5 + 5*PREFIX, GRID)
    term = A*(1 + 2*coarse + U) + U/16
    assert coarse < F(1, 100) and term < F(1, 8)
    assert 2*term + U/8 < F(1, 4)
    assert 4*term + U/2 < F(1, 2) and 1 + coarse + 4*term + U/2 < 2
    rounding = 2*(A+B)*U + 4*U/16 + 2*U/8 + U/4 + U
    assert rounding < F(9, 4)*U < F(1, GRID)
    survival = 1 - F(4*PREFIX, GRID) / STAY
    dyadic_lower = (1 - root - F(5, GRID) - PREFIX*F(9, 4)*U) / 2
    assert 0 < survival < 1 and dyadic_lower > 0
    lower = survival*dyadic_lower
    assert lower == F(1077505888391178733359689965281, 21550060203879899825443954491392)
    return lower


def rows_at(radius):
    delta = REFERENCE - radius
    p = (A-radius, B+radius, 1-A-B)
    q = (A-REFERENCE, B+REFERENCE, 1-A-B)
    last_p = (B-radius, B, 1-2*B+radius)
    last_q = (B-REFERENCE, B+delta, 1-2*B+radius)
    for row in (p, q, last_p, last_q):
        assert min(row) > 0 and sum(row) == 1
    for k in (0, 2):
        other_p = (k*A-radius, k*B+radius, 1-k*(A+B)) if k else (F(1),)
        other_q = (k*A-REFERENCE, k*B+REFERENCE, 1-k*(A+B)) if k else (F(1),)
        knots = {b/a for a, b in (*zip(p, q), *zip(other_p, other_q))}
        for t in knots:
            assert sum(max(b-t*a, 0) for a, b in zip(p, q)) >= sum(
                max(b-t*a, 0) for a, b in zip(other_p, other_q)
            )
    return p, q, last_p, last_q


def check_closer(lower):
    p, _, last_p, _ = rows_at(CLOSER)
    delta = REFERENCE - CLOSER
    budget = delta**2 * (PREFIX*(1/p[0] + 1/p[1]) + 1/last_p[0] + 1/last_p[1])
    assert 0 < budget < 1
    chi_square = budget / (1-budget)
    assert LIMIT < CLOSER_LOWER < lower < F(1, 2)
    slack = (lower-CLOSER_LOWER)**2 - CLOSER_LOWER*(1-CLOSER_LOWER)*chi_square
    assert slack > 0
    print(f"closer_raw_tv={CLOSER} strict_lower={CLOSER_LOWER} squared_slack={slack}")


@cache
def powers(base):
    result = [1]
    for _ in range(PREFIX):
        result.append(result[-1]*base)
    return result


def binomial_tail(count, start, up, neutral):
    if start > count:
        return 0
    if start == 0:
        return (up + neutral)**count
    weight = comb(count, start)*powers(up)[start]*powers(neutral)[count-start]
    total = weight
    for j in range(start, count):
        weight, remainder = divmod(weight*(count-j)*up, (j+1)*neutral)
        assert remainder == 0
        total += weight
    return total


def check_target(lower):
    scaled = tuple(tuple(x*DEN for x in row) for row in rows_at(TARGET_RADIUS))
    assert all(x.denominator == 1 for row in scaled for x in row)
    p, q, last_p, last_q = (tuple(map(int, row)) for row in scaled)
    t = F(q[0], p[0])**34 * F(q[1], p[1])**22
    above_p = above_q = states = ties = tie_p = tie_q = 0
    for u, v in zip(last_p, last_q):
        for i in range(PREFIX + 1):
            remaining = PREFIX-i
            left = t.denominator * powers(q[0])[i] * v
            right = t.numerator * powers(p[0])[i] * u

            def compare(j):
                return left*powers(q[1])[j] - right*powers(p[1])[j]

            lo, hi = -1, remaining+1
            while hi-lo > 1:
                mid = (hi+lo)//2
                if compare(mid) > 0:
                    hi = mid
                else:
                    lo = mid
            prefix_p = comb(PREFIX, i)*powers(p[0])[i]*u
            prefix_q = comb(PREFIX, i)*powers(q[0])[i]*v
            states += remaining+1-hi
            above_p += prefix_p*binomial_tail(remaining, hi, p[1], p[2])
            above_q += prefix_q*binomial_tail(remaining, hi, q[1], q[2])
            if lo >= 0 and compare(lo) == 0:
                ties += 1
                multiplicity = comb(remaining, lo)
                tie_p += prefix_p*multiplicity*powers(p[1])[lo]*powers(p[2])[remaining-lo]
                tie_q += prefix_q*multiplicity*powers(q[1])[lo]*powers(q[2])[remaining-lo]
    assert (states, ties) == (77534, 1) and t*tie_p == tie_q > 0
    denominator = DEN**(PREFIX+1)
    floor = F(above_p, denominator) + (lower-F(above_q, denominator))/t
    assert F("0.049965124813059915") < TARGET_LOWER < floor < TARGET_LOWER + F(1, 10**18) < LIMIT
    print(f"target_raw_tv={TARGET_RADIUS} strict_lower={TARGET_LOWER} tail_states={states} ties={ties}")
    return above_p, above_q, tie_p, tie_q


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, default=CAPTURE)
    args = parser.parse_args()
    check_model()
    lower = reference_lower(args.capture)
    print(f"reference_raw_tv={REFERENCE} risk_lower={lower}")
    check_closer(lower)
    check_target(lower)
    print("final_class_shift=PASS")


if __name__ == "__main__":
    main()
