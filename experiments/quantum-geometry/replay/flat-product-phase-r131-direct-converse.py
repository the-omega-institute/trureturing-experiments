#!/usr/bin/env python3
"""Check the pinned direct 52.363 ppm full-history converse in exact arithmetic."""

from fractions import Fraction as F
from hashlib import sha256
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


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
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
    print(json.dumps(dict(
        radius=str(RADIUS), ppm="52.363", paid_cap_excluded=279,
        capture_sha256=CAPTURE_SHA, root_hex=root_hex, root_exact=str(root),
        reliability_allowance=str(ALLOWANCE), risk_lower=str(risk_lower),
        strict_margin=str(margin), born=born, routing=routing, menu=menu,
    ), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
