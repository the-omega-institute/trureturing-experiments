"""Certify an exact reflection-point ADM obstruction on both critical ends."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from json import loads
from math import factorial
from pathlib import Path
from runpy import run_path

THRESHOLD = "radiation-four-standing-threshold"
ROOT_SHA = "0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a"
THRESHOLD_SHA = "4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925"


def reflection_rows(root, orientation, phase):
    s, *coordinates = root
    X = s**4
    shapes = [1, *coordinates[1::2]]
    velocities = [s*w for w in coordinates[::2]]
    signs = [orientation*(-1)**(n*phase) for n in range(1, 5)]
    shape = sum(a*sign for a, sign in zip(shapes, signs, strict=True))
    curvature = -sum(n*n*a*sign for n, (a, sign) in
                     enumerate(zip(shapes, signs, strict=True), 1))
    momentum = sum((w+X*n*n*a/2)*sign for n, (a, w, sign) in
                   enumerate(zip(shapes, velocities, signs, strict=True), 1))
    return X, shape, curvature, momentum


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
    fixtures = ((1, 1, "0.89", "0.0269", "0.469", 6),
                (-1, 0, "0.908", "0.169", "0.528", 5))
    for orient, phase, upper_u, lower_d, upper_p, amplitude in fixtures:
        X, u, d, p = reflection_rows(root, orient, phase)
        X_low = Q("0.002702")
        b, d_low, p_cap = map(Q, (upper_u, lower_d, upper_p))
        assert X.low > X_low and u.high < -b and d.low > d_low and p.abs_upper() < p_cap
        alpha = 2*b*amplitude
        assert alpha > 1
        exp_lower = sum(alpha**j/factorial(j) for j in range(33))
        upper = 9+p_cap**2*amplitude**2-3*X_low*d_low*amplitude*exp_lower
        assert upper < 0
        print("orientation", orient, "phase multiple of pi", phase,
              "amplitude", amplitude, "upper bound", float(upper))
    for n in range(1, 5):
        for phase in (0, 1):
            assert (-1)**n*(-1)**(n*phase) == (-1)**(n*(1-phase))
    print("both translated reflection points follow by exact mode parity")


if __name__ == "__main__":
    main()
