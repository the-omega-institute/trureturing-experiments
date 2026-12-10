"""Replay the actual precritical axial force at each signed outer radius."""

from argparse import ArgumentParser
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

import mpmath as mp

INCOMING_SHA = "613531dae8d52848abca39f2767426ed52f13e5c9952559b5386274181680442"


def load(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest
    return run_path(str(path))


def axial_coefficients(family, h):
    rows = family(h)
    return [rows.get((j,)+(0,)*7, mp.mpf(0)) for j in range(5)]


def check_force(family):
    # Conformal time has the same first opening as the normalized drift clock.
    # Its smooth rescaling and arguments produce only O(h) changes to the force.
    at_critical = axial_coefficients(family, 0)
    difference_step = mp.mpf("1e-28")
    plus = axial_coefficients(family, difference_step)
    minus = axial_coefficients(family, -difference_step)
    kappa = -(plus[4]-minus[4])/(2*difference_step)
    cubic = at_critical[3]
    K = 3*cubic/(4*kappa)
    assert min(kappa, cubic, K) > 0
    assert abs(at_critical[4]) < mp.mpf("1e-48")
    samples = [v*K for v in map(mp.mpf, ("-2", "-1", "-.25", ".25", ".75", "1", "1.25", "2"))]

    def limit(v):
        return v*v*(3*cubic-4*kappa*v)

    assert abs(limit(K)) < mp.mpf("1e-80")
    assert all(limit(v)>0 for v in samples if v<0 or 0<v<K)
    assert all(limit(v)<0 for v in samples if v>K)
    before = None
    for h in map(mp.mpf, ("1e-9", "1e-10", "1e-11", "1e-12")):
        coefficients = axial_coefficients(family, h)
        error = max(abs(sum(j*coefficients[j]*(v/h)**(j-1)*h*h
                            for j in range(1, 5))-limit(v)) for v in samples)
        if before is not None:
            assert error < before/5
        before = error
        print("h", mp.nstr(h), "max scaled axial force error", mp.nstr(error, 9))
    assert before < mp.mpf("1e-13")
    print("certified-ray midpoint projected center", mp.nstr(K, 12))


def main():
    mp.mp.dps = 85
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    names = {
        "incoming": "radiation-four-standing-incoming-loss",
        "frozen": "radiation-four-standing-frozen-channels",
        "threshold": "radiation-four-standing-threshold",
        "two": "radiation-two-standing-drift",
    }
    for key, name in names.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/f"ch39-{name}.py")
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/names["threshold"]/"root-seed.json")
    args = parser.parse_args()
    incoming = load(args.incoming, INCOMING_SHA)
    frozen = load(args.frozen, incoming["FROZEN_SHA"])
    threshold = load(args.threshold, frozen["THRESHOLD_SHA"])
    two = load(args.two, threshold["PINS"]["two"][1])
    assert sha256(args.root_seed.read_bytes()).hexdigest() == frozen["ROOT_SHA"]
    cubic, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    root = list(map(mp.mpf, loads(args.root_seed.read_text())["center"]))
    _, family = incoming["physical_family"](frozen, cubic, quartic, root)
    check_force(family)
    # Translating by half a spatial period preserves the polynomial exactly,
    # so the same chart conjugated by the parity matrix has identical forces.
    for table in (cubic, quartic):
        for powers in table:
            assert sum(p for p,s in zip(powers, threshold["ODD_TRANSLATION"]) if s<0)%2 == 0
    print("exact half-period coefficient symmetry")


if __name__ == "__main__":
    main()
