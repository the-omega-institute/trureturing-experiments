"""Replay the four-standing ray geometry and exact trace barrier margins."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

THRESHOLD = "radiation-four-standing-threshold"
ROOT_SHA = "0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a"
THRESHOLD_SHA = "4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925"


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for key, slug in (("two", "radiation-two-standing-drift"),
                      ("critical", "radiation-three-standing-critical-geometry"),
                      ("threshold", THRESHOLD)):
        parser.add_argument("--"+key, type=Path, default=sibling/slug/f"ch39-{slug}.py")
    parser.add_argument("--root-seed", type=Path, default=sibling/THRESHOLD/"root-seed.json")
    args = parser.parse_args()
    assert sha256(args.threshold.read_bytes()).hexdigest() == THRESHOLD_SHA
    threshold = run_path(str(args.threshold))
    root_bytes = args.root_seed.read_bytes()
    assert sha256(root_bytes).hexdigest() == ROOT_SHA
    for key in ("two", "critical"):
        script = getattr(args, key)
        assert sha256(script.read_bytes()).hexdigest() == threshold["PINS"][key][1]
    two, critical = (run_path(str(path)) for path in (args.two, args.critical))
    _, quartic = threshold["tables"](two["FourierPolynomial"], two["interpolate"])
    root = threshold["root_enclosure"](threshold["scaled_polynomial"](quartic),
                                       loads(root_bytes), critical)
    # The first cosine controls the sign of the shape derivative.
    shape = [1, root[2], root[4], root[6]]
    dominance = sum(n*n*a.abs_upper() for n, a in
                    enumerate(shape[1:], 2))
    assert dominance < Q("0.974")

    # Core comparison and an all-slopes margin on the taper.
    epsilon = Q("0.0001")
    s0, s1 = Q(11, 10), Q(6, 5)
    min_e = 1-s0*s0/2
    # e < 3 by the factorial series, and 3*s0 < 4.
    max_exp = 3**4
    assert min_e*(6-3*s0)-epsilon*max_exp > 1
    taper_gap = (3*(s0*s0-1)*min_e*min_e
                 -3*s0*epsilon*max_exp-(epsilon*max_exp)**2)
    assert taper_gap > Q(7, 100)
    assert 33-21*s1*s1 > 0
    assert s1*s1/2 > Q(4, 7)
    print("first harmonic dominance bound", float(dominance))
    print("core, taper and exterior rational margins passed")


if __name__ == "__main__":
    main()
