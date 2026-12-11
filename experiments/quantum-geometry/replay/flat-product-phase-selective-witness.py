"""Verify the R101 strict endpoint from the two source-bound Bellman captures."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import re
from runpy import run_path


HERE = Path(__file__).resolve().parent
SELECTIVE = HERE / "flat-product-phase-selective-reveal.cpp"
PHYSICAL = HERE / "flat-product-phase-product-converse.py"
SOURCE_HASHES = {
    SELECTIVE: "0b70ac6e14efa9532487d3f7023bb57374502320e275e8ab23786ee992e49aaa",
    PHYSICAL: "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397",
}
ANCHORS = (
    (52809110, "7e34372af2eef703c0ca72be73d6702efa0f5ecf492f6e1a7f243ceb27ba2b49"),
    (52809127, "145c8ad66b38d6d17b924aa70b843543b5869ad33523b953f86291b4a29434ce"),
)
HORIZON = 279
Q = 2**48
U = F(1, 2**53)
A0, B0 = F(14, 125), F(6, 125)
HIT = A0 + B0
STAY = 1 - 2 * HIT
TARGET = F(1, 20)
RAW_TV = F(5280912573, 10**14)
PPM = 10**6 * RAW_TV
EXPECTED_MARGIN = F(
    4077604583422684666066025840905134293,
    5459055654197309867032576000000000000000000000000000,
)


def pinned_bytes(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise SystemExit(f"SHA256 mismatch for {path}")
    return data


def read_anchor(path, units, digest):
    lines = pinned_bytes(path, digest).decode("ascii").splitlines()
    double_high = 224000000000 - units
    single_high = 224000000000 - 2 * units
    assert lines[0] == (
        f"selective=1 high={double_high},{double_high},{single_high}"
        f" denominator=4000000000000 grid={Q} caps=17,17,17,17,17,22"
        " states=104472312 impossible_geometry_states=721"
    )
    match = re.fullmatch(
        r"h=279 root_floor=([0-9]+) risk_grid_numerator_ceiling=([0-9]+) "
        r"root_hex=(0x1\.[0-9a-f]+p-1)",
        lines[-1],
    )
    assert match is not None
    root_floor, risk_ceiling, hex_root = match.groups()
    root = F(float.fromhex(hex_root))
    assert int(root_floor) == root * Q // 1 == Q - int(risk_ceiling)
    print(f"anchor_microppm={units} h={HORIZON} root_hex={hex_root}")
    return (1 - root) / 2


def check_error_constants():
    coarse_error = F(1 + 5 * HORIZON, Q)
    assert coarse_error < F(1, 100)
    term = A0 * (1 + 2 * coarse_error + U) + U / 16
    assert term < F(1, 8)
    assert 2 * term + U / 8 < F(1, 4)
    assert 4 * term + U / 2 < F(1, 2)
    assert 1 + coarse_error + 4 * term + U / 2 < 2
    gain_error = 4 * U / 16 + 2 * U / 8 + U / 4
    assert 2 * HIT * U + gain_error + U < F(9, 4) * U < F(1, Q)

    assert 0 < RAW_TV <= F(529, 10**7)
    min_gap = A0 - B0 - 2 * F(529, 10**7)
    assert min_gap > 0 and STAY == F(17, 25)
    for k in (1, 2):
        ordinary = 2 / B0
        capped = 1 / B0 + 4 / min_gap
        assert max(ordinary, capped) / k + 1 / STAY < 85


def check_margin(captures):
    binary_risk_error = HORIZON * F(9, 4) * U / 2
    survival = 1 - F(4 * HORIZON, Q) / STAY
    assert 0 < survival < 1
    margins = []
    for path, (units, digest) in zip(captures, ANCHORS):
        risk = read_anchor(path, units, digest) - F(1, 2 * Q) - binary_risk_error
        assert risk > 0
        margins.append((F(units, 10**6), survival * risk - TARGET))
    (left, lower_left), (right, lower_right) = margins
    assert left < PPM < right
    curvature = F(HORIZON * 85, 10**12)
    assert curvature == F(4743, 200000000000)
    weight = (PPM - left) / (right - left)
    margin = (1 - weight) * lower_left + weight * lower_right
    margin -= curvature * (PPM - left) * (right - PPM) / 2
    assert margin == EXPECTED_MARGIN > 0
    print(f"witness_ppm=52.80912573 raw_tv={RAW_TV} risk_minus_1/20_lower={margin}")


def check_physical_rows():
    source = run_path(str(PHYSICAL))
    source["check_fixtures_and_bases"]()
    registry, settings = source["REGISTRY"], source["EDGE_SETTINGS"]
    bases = [source["basis"](i) for i in range(5)]
    channels = [
        source["transition"](source["sign_swap"](RAW_TV, i, (F(1, 2), F(1, 2))))
        for i in range(5)
    ]
    rows = cells = 0
    digest = sha256()
    for fixture in source["FIXTURES"]:
        x, y, c, z = fixture
        signs = dict(zip(registry, (x, y, x*c, y*c, c, z)))
        matrix = source["density"](fixture)
        for i, j in source["RAW_PORTS"]:
            live = {edge for edge in registry if settings[edge] == (i, j)}
            k = len(live)
            pairs = tuple(product(bases[i], bases[j]))
            ideal = tuple(source["born"](matrix, a[0], b[0]) for a, b in pairs)
            actual = source["apply"](ideal, channels[i])
            for ((_, a, u), (_, b, v)), value in zip(pairs, actual):
                edge = a, b
                expected = F(1, 25)
                if edge in live:
                    expected -= (F(2, 125) - RAW_TV / (2*k)) * u * v * signs[edge]
                assert value == expected > 0
                digest.update(f"{value}\n".encode("ascii"))
                cells += 1
            assert sum(actual) == 1
            assert source["total_variation"](ideal, actual) == (RAW_TV if k else 0)
            rows += 1
    assert (rows, cells) == (400, 10000)
    row_hash = digest.hexdigest()
    assert row_hash == "04a8c449f2a8a8e28f85858539badc0e268cb59287e37c56d7a661859158b1d6"
    print(f"exact_fine_rows={rows} cells={cells} sha256={row_hash}")


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--captures", type=Path, nargs=2, metavar=("LEFT", "RIGHT"),
                        default=[HERE / "phase-r101-captures" / f"{units}.txt"
                                 for units, _ in ANCHORS])
    args = parser.parse_args()
    for path, digest in SOURCE_HASHES.items():
        pinned_bytes(path, digest)
    check_error_constants()
    check_margin(args.captures)
    check_physical_rows()
    print("strict_279_exclusion=PASS")


if __name__ == "__main__":
    main()
