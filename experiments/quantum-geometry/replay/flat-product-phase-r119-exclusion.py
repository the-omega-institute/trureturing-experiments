"""Authenticate and replay the R119 two-shot full-record exclusion."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json
import os
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CAPTURES = HERE / "phase-r119-exclusion-captures"
PREFIX = "flat-product-phase-"
UNITS = 5278870000
DEN = 10**14
G = 2**48
U = Q(1, 2**53)
R = Q(UNITS, DEN)
EPS = Q(128 + 277*5, G)
CAPTURE_HASHES = {
    UNITS: "4ca67c4b31244ebc13f2b33c8614d4546cc743b091b68671e76eec0e1670b1f5",
    5279200000: "cc9f40fb9bd8a35ea34b817a3876b49876a63e292cc738c96b6c5694acebc3c0",
    5275000000: "30118f531dac3fdb852ab4460e9758b7c676ae62ac5814bea54afb8789424e8d",
}
SOURCES = {
    "final-class-shift.cpp": "4e5ab8de840cd93717495e538fb4f079a11bf6769cdbec6ad3e3bdf1172b669a",
    "final-class-shift.py": "37ed2d59a3ee51e0169887b0d114240f9771c51fd8406ca5a0f938ea91c0ac03",
    "product-converse.py": "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397",
    "two-shot-generate.py": "e424fd1612bb8fd3498ee35ce0f26262aca99cd0345d2d4532cc6c80e03efc15",
    "two-shot.hpp": "0055868881e1ebbf60d39ea8ae2219f95eed7040ce9a7cb0b924ae86d9a70ec6",
    "two-shot-audit.py": "42d4c93d9a7fdd8f30e8a1a9cf3e55092f371dc587dd4b77b9dc55a85b3a525c",
}
GENERATED_SHA = "26e171c0c36744f788172c6ad47e5fe2ce8497b29b360c2dfcd9f3f93c851bbb"
BUILD = ["c++", "-std=c++17", "-O3", "-fopenmp", "-march=x86-64-v3",
         "-ffp-contract=off", "-Wall", "-Wextra", "-Werror"]


def authenticated(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return data


def check_error_budget(radius):
    # Rational versions of the bounds in the numerical enclosure proof.
    assert 0 < radius < Q(1, 10000) < Q(6, 125)
    assert 4*Q(1, G) + 2*U < Q(5, G)
    posterior_error = 10*Q(1, G) + 16*U
    row_coordinate_error = (34+2*3)*U
    report_weight_error = posterior_error + 5*row_coordinate_error + 80*U
    assert report_weight_error == 616*U
    evaluation_error = 5*160*U + 10*U
    assert (1+2*radius)*report_weight_error + evaluation_error < Q(128, G)
    assert Q(5+4+1, G) < Q(128, G)
    assert 24*U < Q(1, G)
    assert EPS == Q(1513, G) < Q(1, 100)
    assert 1+2*EPS < 2
    assert 1+EPS + Q(8, 25)*(1+2*EPS) + 24*U < 2


def exact_capture(units):
    capture = CAPTURES / f"{units}.txt"
    data = authenticated(capture, CAPTURE_HASHES[units])
    assert (CAPTURES / f"{units}.exit").read_bytes() == b"0\n"
    line, diagnostic, *rows = data.decode("ascii").splitlines()
    hi = 7*(4*DEN//125)
    assert line == (
        f"selective=1 high={hi-units},{hi-units},{hi-2*units} "
        f"denominator={4*DEN} grid={G} caps=17,17,17,17,17,22 "
        "states=104472312 impossible_geometry_states=721"
    )
    match = re.fullmatch(r"two_shot=1 last_z=1 improvement_count=(\d+)", diagnostic)
    assert match and 0 < int(match[1]) <= 2*(104472312//24-721)
    assert len(rows) == 7
    for horizon, row in zip((50,100,150,200,250,278,279), rows):
        fields = re.fullmatch(
            r"h=(\d+) root_floor=(\d+) risk_grid_numerator_ceiling=(\d+) "
            r"root_hex=(0x[0-9a-f.]+p[-+]\d+)", row)
        assert fields and int(fields[1]) == horizon
        v = Q(float.fromhex(fields[4]))
        assert 0 <= v <= 1 and v*G//1 == int(fields[2])
        assert G-int(fields[2]) == int(fields[3])
    check_error_budget(Q(units, DEN))
    lower = (1-v-EPS)/2
    decimal = Q(lower*10**18//1, 10**18)
    assert decimal < lower
    return {
        "radius": str(Q(units, DEN)),
        "ppm": f"{units//10**8}.{units%10**8:08d}",
        "root_hex": fields[4],
        "root_exact": str(v),
        "reliability_error": str(EPS),
        "risk_lower_exact": str(lower),
        "risk_strict_decimal_lower": str(decimal),
        "strict_exclusion": lower > Q(1,20),
        "diagnostic_improvement_count": int(match[1]),
        "capture_sha256": CAPTURE_HASHES[units],
    }


def replay(audit, native):
    # The generator operates only on an authenticated parent in private scratch.
    with TemporaryDirectory(prefix="phase-r119-") as scratch:
        scratch = Path(scratch)
        for source, destination in (
            ("final-class-shift.cpp", "parent.cpp"),
            ("two-shot.hpp", "two-shot.hpp"),
            ("product-converse.py", PREFIX + "product-converse.py"),
        ):
            shutil.copyfile(HERE / (PREFIX + source), scratch / destination)
        subprocess.run([sys.executable, "-B", str(HERE / (PREFIX + "two-shot-generate.py"))],
                       cwd=scratch, check=True)
        authenticated(scratch / "two-shot.cpp", GENERATED_SHA)
        if audit or native:
            result = subprocess.check_output(
                [sys.executable, "-B", str(HERE / (PREFIX + "two-shot-audit.py"))],
                cwd=scratch, text=True)
            assert result == ("exact_fine_label_candidate_checks=35 accepted_moves=8 "
                              "max_error=815809033/549755813888000000000000\n")
            print(result, end="", file=sys.stderr)
        if native:
            subprocess.run(BUILD + [str(scratch / "two-shot.cpp"), "-lcrypto",
                                    "-o", str(scratch / "native")], cwd=scratch, check=True)
            env = dict(os.environ, OMP_NUM_THREADS="8", OMP_PROC_BIND="spread", OMP_PLACES="cores")
            fresh = subprocess.check_output([str(scratch / "native"), str(UNITS)],
                                            cwd=scratch, env=env)
            assert fresh == (CAPTURES / f"{UNITS}.txt").read_bytes()
            print("fresh_279_root_capture=byte_identical", file=sys.stderr)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true", help="reconstruct sample transports with exact fine rows")
    parser.add_argument("--native", action="store_true", help="also regenerate the full target capture")
    args = parser.parse_args()
    for name, digest in SOURCES.items():
        authenticated(HERE / (PREFIX + name), digest)
    run_path(str(HERE / (PREFIX + "final-class-shift.py")))["check_model"]()
    replay(args.audit, args.native)
    results = [exact_capture(units) for units in CAPTURE_HASHES]
    target = results[0]
    assert target["root_hex"] == "0x1.ccccccc7756bap-1"
    exact = Q(target["risk_lower_exact"])
    assert exact == Q(450359965513235, 9007199254740992)
    assert exact > Q("0.050000000308218495") > Q(1, 20)
    assert [result["strict_exclusion"] for result in results] == [True, True, False]
    print(json.dumps({"endpoints": results}, indent=2))


if __name__ == "__main__":
    main()
