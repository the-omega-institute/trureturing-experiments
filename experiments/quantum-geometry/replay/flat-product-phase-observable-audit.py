"""Check the projected Born rows and the direct and interpolated risk bounds."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import re

HERE = Path(__file__).resolve().parent
POLICY = HERE / "flat-product-phase-observable-policy.cpp"
PHYSICAL = HERE / "flat-product-phase-product-converse.py"
CAPTURE = HERE / "phase-r103-captures" / "observable-policy.txt"
DIRECT_CAPTURE = HERE / "phase-r105-captures" / "observable-policy.txt"
R107_CAPTURES = HERE / "phase-r107-captures"
R107_CAPTURE = R107_CAPTURES / "observable-policy-fine.txt"
HORIZON = 279
AGREE, DISAGREE = F(14, 125), F(6, 125)
TARGET = F(1, 20)
PPM = 10**6
BALANCED_RADIUS = F(52, PPM)
DIRECT_TV_UNITS = 49223
DIRECT_RADIUS = F(DIRECT_TV_UNITS, 10**9)
R107_TV_UNITS = 49223880
R107_RADIUS = F(R107_TV_UNITS, 10**12)


def pinned_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise SystemExit(f"SHA256 mismatch for {path}")
    return data


def check_projected_rows():
    pinned_bytes(PHYSICAL, "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397")
    model = run_path(str(PHYSICAL))
    model["check_fixtures_and_bases"]()
    edges = tuple(model["REGISTRY"])
    assert tuple(a for a, _ in edges) == ((1, 2), (0, 3), (1, 3), (0, 2), (2, 3), (0, 1))
    settings = ((4, 0), (4, 0), (2, 3), (1, 2), (0, 1), (3, 4))
    assert tuple(model["EDGE_SETTINGS"][edge] for edge in edges) == settings
    bases = [model["basis"](i) for i in range(5)]
    channels = [
        model["transition"](model["sign_swap"](BALANCED_RADIUS, i, (F(1, 2), F(1, 2))))
        for i in range(5)
    ]
    patterns = cells = 0
    digest = sha256()
    for fixture in model["FIXTURES"]:
        x, y, c, z = fixture
        signs = (x, y, x*c, y*c, c, z)
        rho = model["density"](fixture)
        for i, j in model["RAW_PORTS"]:
            pairs = list(product(bases[i], bases[j]))
            nominal = tuple(model["born"](rho, a[0], b[0]) for a, b in pairs)
            balanced = model["apply"](nominal, channels[i])
            assert sum(nominal) == sum(balanced) == 1
            live = [e for e, setting in enumerate(settings) if (i, j) == setting]
            assert model["total_variation"](nominal, balanced) == (BALANCED_RADIUS if live else 0)
            for bits in product((False, True), repeat=len(live)):
                active = [edge for edge, keep in zip(live, bits) if keep]
                nominal_hits, balanced_hits = Counter(), Counter()
                for ((_, a, u), (_, b, v)), p, q in zip(pairs, nominal, balanced):
                    assert F(3, 125) <= p <= F(7, 125) and q > 0
                    assert DIRECT_RADIUS <= p and p + DIRECT_RADIUS <= 1
                    hits = [edge for edge in active if edges[edge] == (a, b)]
                    assert len(hits) <= 1
                    if hits:
                        edge, = hits
                        key = (edge, -u*v*signs[edge])
                    else:
                        key = (None, 0)
                    nominal_hits[key] += p
                    balanced_hits[key] += q
                stay = (None, 0)
                expect_nominal = {stay: 1 - len(active)*(AGREE + DISAGREE)}
                expect_balanced = expect_nominal.copy()
                for edge in active:
                    shift = BALANCED_RADIUS / len(live)
                    expect_nominal[(edge, 1)] = AGREE
                    expect_nominal[(edge, -1)] = DISAGREE
                    expect_balanced[(edge, 1)] = AGREE - shift
                    expect_balanced[(edge, -1)] = DISAGREE + shift
                assert nominal_hits == expect_nominal and balanced_hits == expect_balanced
                assert min(nominal_hits.values()) >= DISAGREE
                for key in expect_nominal:
                    digest.update(f"{key} {nominal_hits[key]} {balanced_hits[key]}\n".encode("ascii"))
                patterns += 1
            cells += len(nominal)
    assert (patterns, cells) == (512, 10000)
    row_hash = digest.hexdigest()
    assert row_hash == "ff6c44d94643226f2b8badd5f3ec657fa959d0a73edcef9fc254f647217b9883"
    print(f"exact raw cells={cells} projected cap patterns={patterns} sha256={row_hash}")


def read_risk(line, model, ppm, tv_units, tv_denominator=10**9, risk_denominator=10**12):
    match = re.fullmatch(
        rf"{model} radius_ppm={re.escape(str(ppm))} raw_tv={tv_units}/{tv_denominator} "
        rf"risk=\[(\d+),(\d+)\]/{risk_denominator} strict_pass=([01])",
        line,
    )
    assert match is not None
    lower, upper, passes = map(int, match.groups())
    assert 0 <= lower <= upper <= risk_denominator and upper - lower == HORIZON
    assert passes == (F(upper, risk_denominator) < TARGET)
    print(line)
    return F(lower, risk_denominator), F(upper, risk_denominator)


def read_capture(path):
    lines = pinned_bytes(
        path, "5888806eae2802f6dc8d8d9b820d825594e128357950a89455578619904c983e"
    ).decode("ascii").splitlines()
    assert lines[:2] == [
        "caps=11,11,11,11,3,12 tune=50000 shared_penalty=75000 "
        "orbit_states=1610947 oriented_states=48972175",
        "planning_grid_reliability=966360575/1073741824",
    ]
    assert len(lines) == 5
    bounds = []
    for line, model, ppm in zip(lines[2:], ("joint_tv", "joint_tv", "balanced"), (48, 50, 52)):
        bounds.append(read_risk(line, model, ppm, ppm*1000))
    return bounds


def check_interpolation(bounds):
    (_, upper_a), (lower_b, upper_b), (_, upper_balanced) = bounds
    assert upper_a < TARGET < lower_b and upper_balanced < TARGET
    a, b = F(48, PPM), F(50, PPM)
    minimum_mass = DISAGREE - b
    assert minimum_mass > 0
    cross_square = (2 / minimum_mass)**2 * (HORIZON * (HORIZON - 1) // 2)

    # The lifted laws along every segment belong to the joint-TV ball at b.
    assert 0 < upper_b < F(1, 2)
    variance = upper_b * (1 - upper_b)
    curvature_square = 4 * variance * cross_square
    assert cross_square < 8220**2
    assert 3583**2 < 4 * variance * 8220**2 < 3584**2
    assert 3580**2 < curvature_square < 3581**2

    def margin(radius, curvature):
        assert a < radius < b
        weight = (radius - a) / (b - a)
        chord = (1 - weight) * upper_a + weight * upper_b
        return TARGET - chord - F(curvature, 2) * (radius - a) * (b - radius)

    original = F(246071, 5000000000)
    original_margin = margin(original, 8220)
    assert original_margin == F(211424351, 2500000000000000000) > 0
    print(f"original_r103_ppm=49.2142 raw_tv={original} margin={original_margin}")

    safe = F(4921447271, 100000000000000)
    next_point = safe + F(1, 10**14)
    safe_margin = margin(safe, 3581)
    next_margin = margin(next_point, 3581)
    assert safe_margin == F(1193473017186221, 20000000000000000000000000000) > 0
    assert next_margin == -F(7680174647739, 312500000000000000000000000) < 0
    print(f"upper_endpoint_error {upper_b} variance {variance} curvature 3581")
    print(f"safe_ppm {PPM*safe} raw_tv {safe} margin {safe_margin}")
    print(f"first_unsettled_ppm {PPM*next_point} margin {next_margin}")
    print("strict_279_uniform_success=PASS")


def check_direct(path):
    lines = pinned_bytes(
        path, "af66af2e12bb8fa9c2dfa5c96441801c14194e8c812c72adb23ab8b5f7ee4c49"
    ).decode("ascii").splitlines()
    assert len(lines) == 3
    assert lines[:2] == [
        "caps=12,12,12,12,4,13 tune=50000 shared_penalty=50000 "
        "orbit_states=3107230 oriented_states=94921875",
        "planning_grid_reliability=966414864/1073741824",
    ]
    lower, upper = read_risk(lines[2], "joint_tv", "49.223", DIRECT_TV_UNITS)
    assert (lower, upper) == (F(49999999452, 10**12), F(49999999731, 10**12))
    margin = TARGET - upper
    assert margin == F(269, 10**12) > 0
    print(f"direct_safe_ppm={PPM*DIRECT_RADIUS} raw_tv={DIRECT_RADIUS} margin={margin}")
    print("strict_279_direct_uniform_success=PASS")
    return lines


def check_r107(path):
    # The projected-row check verifies this mass range for every fine label.
    # A whole transfer fits both endpoints of any distinct-label move.
    assert R107_RADIUS <= F(100, PPM) <= min(F(3, 125), 1 - F(7, 125))
    fine = pinned_bytes(
        path, "5f2051efc1765286d3766a1bedc693235402a98baa4194e9479d0c883fb83489"
    ).decode("ascii").splitlines()
    coarse = pinned_bytes(
        R107_CAPTURES / "observable-policy-coarse.txt",
        "38558d6f9ea47098a98a114ed4d8c0163fae9c36c073b5df93dbfec63a8de02f",
    ).decode("ascii").splitlines()
    assert fine[:2] == coarse[:2] == [
        "caps=13,13,13,13,5,14 tune=50000 shared_penalty=50000 "
        "orbit_states=5527365 oriented_states=169529679",
        "planning_grid_reliability=966414872/1073741824",
    ]
    assert len(fine) == 3 and len(coarse) == 4
    lower, upper = read_risk(fine[2], "joint_tv", "49.223880", R107_TV_UNITS, 10**12, 10**14)
    assert (lower, upper) == (F(4999999977692, 10**14), F(4999999977971, 10**14))
    margin = TARGET - upper
    assert margin == F(22029, 10**14) > 0
    assert (R107_RADIUS - DIRECT_RADIUS) * PPM == F(11, 12500)
    failed_lower, _ = read_risk(coarse[2], "joint_tv", "49.224", 49224)
    assert failed_lower - TARGET == F(647, 10**12) > 0
    farther_lower, _ = read_risk(coarse[3], "joint_tv", "49.23", 49230)
    assert farther_lower - TARGET == F(51200, 10**12) > 0
    print(f"r107_safe_ppm=49.223880 raw_tv={R107_TV_UNITS}/1000000000000 margin={margin}")
    print("strict_279_r107_uniform_success=PASS")


def check_r106_transport(direct_lines):
    lines = pinned_bytes(
        R107_CAPTURES / "r106-with-fail.txt",
        "f6709cc58b44eab661996e07d48d989ab9d5c42281a6e87b0c90f40ec5d3d7e5",
    ).decode("ascii").splitlines()
    assert len(lines) == 4
    assert lines[:3] == direct_lines
    lower, upper = read_risk(lines[3], "joint_tv", "49.224", 49224)
    assert (lower, upper) == (F(50000007879, 10**12), F(50000008158, 10**12))
    source_radius = F(49224, 10**9)
    minimum_mass = DISAGREE - source_radius
    family_radius = F(49223672, 10**12)
    assert minimum_mass > 0 and 0 < upper < F(1, 2)
    assert HORIZON * (2 / minimum_mass) * upper * (1 - upper) < 24**2
    assert 0 < family_radius < R107_RADIUS < source_radius
    family_gap = lower - 24 * (source_radius - family_radius) - TARGET
    endpoint_gap = lower - 24 * (source_radius - R107_RADIUS) - TARGET
    assert family_gap == F(7, 10**12) and endpoint_gap == F(4999, 10**12)
    print(f"r106_family_excluded_ppm=49.223672 margin={family_gap} r107_ppm_margin={endpoint_gap}")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, default=CAPTURE,
                        help="path to a regenerated R103 endpoint capture")
    parser.add_argument("--direct-capture", type=Path, default=DIRECT_CAPTURE,
                        help="path to a regenerated R105 endpoint capture")
    parser.add_argument("--r107", type=Path, nargs="?", const=R107_CAPTURE, metavar="CAPTURE",
                        help="check the R107 certificate, optionally using regenerated stdout")
    args = parser.parse_args()
    pinned_bytes(POLICY, "e0e03c7e32b171069b83b5ac89295bd9ccff645a950420a9abc7f71c7fc3931e")
    check_projected_rows()
    check_interpolation(read_capture(args.capture))
    direct_lines = check_direct(args.direct_capture)
    if args.r107 is not None:
        check_r107(args.r107)
        check_r106_transport(direct_lines)


if __name__ == "__main__":
    main()
