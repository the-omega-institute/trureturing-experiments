"""Replay the exact R111 extension of the R107 joint-TV certificate."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path
from runpy import run_path

REPLAY = Path(__file__).resolve().parent
CAPTURES = REPLAY / "phase-r111-joint-captures"
R107_CAPTURES = REPLAY / "phase-r107-captures"
PREFIX = "flat-product-phase-"
SOURCE_HASHES = {
    "observable-policy.cpp": "e0e03c7e32b171069b83b5ac89295bd9ccff645a950420a9abc7f71c7fc3931e",
    "observable-audit.py": "05309b987724739e13c428e622f0daa11c53b13012e311ecb53970eefd765ee6",
    "product-converse.py": "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397",
    "full-law-audit.py": "f7907c0ee7e7bef9aeb8dc5cd31bce0268937603e0264eb6f78b92e06d3a44a7",
    "censored-bellman.js": "b0533affa50321dcf87f8912e7dd6cd27ad3f2ab0a2de1c45862d84ae030c07b",
}
FINE_HASH = "d9f9bc85d48ee0ce28a5163300a5041f733e710e3a563a7901972b16e214370d"
COARSE_HASH = "38558d6f9ea47098a98a114ed4d8c0163fae9c36c073b5df93dbfec63a8de02f"
NOMINAL_HASH = "ca5272255b9347131b2e73daa025b87622f3c33b9063fdf8c70b0c64c4bb0018"
TARGET = F(1, 20)
HORIZON = 279
PPM = 10**6


def checked(path, digest):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return data


def check_anchors(args):
    for name, digest in SOURCE_HASHES.items():
        checked(REPLAY / (PREFIX + name), digest)
    fine = checked(CAPTURES / "observable-policy-fine.txt", FINE_HASH)
    coarse = checked(R107_CAPTURES / "observable-policy-coarse.txt", COARSE_HASH)
    nominal = checked(CAPTURES / "nominal.jsonl", NOMINAL_HASH)
    for name in ("observable-policy-fine", "observable-policy-coarse", "native-build", "nominal"):
        assert (CAPTURES / (name + ".exit")).read_bytes() == b"0\n"
    for supplied, supplied_exit, original in (
        (args.fine, args.fine_exit, fine),
        (args.coarse, args.coarse_exit, coarse),
        (args.nominal, args.nominal_exit, nominal),
    ):
        if supplied is not None:
            assert supplied.read_bytes() == original, supplied
            assert supplied_exit.read_bytes() == b"0\n", supplied_exit

    audit = run_path(str(REPLAY / (PREFIX + "observable-audit.py")))
    audit["check_projected_rows"]()
    audit["check_r107"](R107_CAPTURES / "observable-policy-fine.txt")
    fine_lines = fine.decode("ascii").splitlines()
    coarse_lines = coarse.decode("ascii").splitlines()
    assert fine_lines[:3] == (R107_CAPTURES / "observable-policy-fine.txt").read_text().splitlines()
    assert fine_lines[:2] == coarse_lines[:2]
    assert len(fine_lines) == 5 and len(coarse_lines) == 4
    risk = {}
    for text, points, tv_grid, risk_grid in (
        (fine_lines, ("49.223880", "49.223906", "49.223907"), 10**12, 10**14),
        (coarse_lines, ("49.224", "49.23"), 10**9, 10**12),
    ):
        for line, ppm in zip(text[2:], points):
            raw = F(ppm) / PPM
            units = raw * tv_grid
            assert units.denominator == 1
            risk[raw] = audit["read_risk"](line, "joint_tv", ppm, int(units), tv_grid, risk_grid)
    lower = run_path(str(REPLAY / (PREFIX + "full-law-audit.py")))["nominal_lower"](
        CAPTURES / "nominal.jsonl"
    )
    assert lower == F(2276575517214829069, 45515100937101770752) > TARGET
    print(f"nominal_278_lower={lower} margin={lower-TARGET}")
    return risk


def transport(risk):
    left, a, b, c = (F(t) / PPM for t in ("49.223880", "49.223906", "49.223907", "49.23"))
    lower_a, upper_a = risk[a]
    lower_b, upper_b = risk[b]
    upper_left, upper_c = risk[left][1], risk[c][1]
    assert 0 < left < a < b < c and upper_a < TARGET < lower_b
    assert 0 < upper_c < F(1, 2)
    K = 3581
    mass_floor = F(6, 125) - c
    assert mass_floor > 0
    assert 4 * (2 / mass_floor)**2 * comb(HORIZON, 2) * upper_c * (1 - upper_c) < K**2

    # Taylor bounds along maximizing fixed transfer plans, in raw TV units.
    low_slope = (lower_a - upper_left) / (b - left) - F(K, 2) * (b - left) - K * (b - a)
    high_slope = (upper_c - lower_a) / (c - b) + F(K, 2) * (c - a) + K * (b - a)
    assert low_slope == F(16019999896151, 2000000000000) > 8
    assert high_slope == F(6435385813051573, 761625000000000) < F(17, 2)
    print(f"strict_local_slope_guards={low_slope},{high_slope}")

    for k in (146, 147, 479, 480):
        r = a + F(k, 10**15)
        upper = upper_a + (upper_b - upper_a) * (r - a) / (b - a) + F(K, 2) * (r - a) * (b - r)
        lower = lower_b - (b - r) * ((upper_c - lower_b) / (c - b) + F(K, 2) * (c - r))
        pass_slack = TARGET - upper
        failure_slack = lower - TARGET
        assert (pass_slack > 0) == (k == 146)
        assert (failure_slack > 0) == (k == 480)
        if k == 146:
            assert pass_slack == F(339999888376649, 500000000000000000000000000000)
        if k == 480:
            assert failure_slack == F(2942599428775611, 423125000000000000000000000000)
        print(f"raw_tv={r} pass_slack={pass_slack} failure_slack={failure_slack}")
    print("strict_279_joint_tv_success_through_ppm=49.223906146")
    print("strict_fixed_action_baseline_failure_from_ppm=49.223906480")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    for name in ("fine", "coarse", "nominal"):
        parser.add_argument("--" + name, type=Path)
        parser.add_argument("--" + name + "-exit", type=Path)
    args = parser.parse_args()
    for name in ("fine", "coarse", "nominal"):
        if bool(getattr(args, name)) != bool(getattr(args, name + "_exit")):
            parser.error(f"Supply --{name} and --{name}-exit together.")
    transport(check_anchors(args))


if __name__ == "__main__":
    main()
