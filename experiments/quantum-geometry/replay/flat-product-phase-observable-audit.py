"""Check the R103 projected Born rows and exact uniform risk interpolation."""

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
HORIZON = 279
AGREE, DISAGREE = F(14, 125), F(6, 125)
TARGET = F(1, 20)
PPM = 10**6
BALANCED_RADIUS = F(52, PPM)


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
                    assert p >= F(3, 125) and q > 0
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


def read_capture(path):
    pinned_bytes(POLICY, "9f481245cade5216fd3c025c45fdfeb20aa1446d4f9903e38fc1e2a397a763f3")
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
        match = re.fullmatch(
            rf"{model} radius_ppm={ppm} raw_tv={ppm*1000}/1000000000 "
            r"risk=\[(\d+),(\d+)\]/1000000000000 strict_pass=([01])",
            line,
        )
        assert match is not None
        lower, upper, passes = map(int, match.groups())
        assert upper - lower == HORIZON
        assert passes == (F(upper, 10**12) < TARGET)
        bounds.append((F(lower, 10**12), F(upper, 10**12)))
        print(line)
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


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, default=CAPTURE,
                        help="path to a regenerated native endpoint capture")
    args = parser.parse_args()
    check_projected_rows()
    check_interpolation(read_capture(args.capture))


if __name__ == "__main__":
    main()
