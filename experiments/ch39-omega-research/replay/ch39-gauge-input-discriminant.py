"""Certify a regular crossing for the central electroweak input at unit radial weight."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

joint = run_path(str(Path(__file__).with_name("ch39-gauge-joint-area.py")))


def verify():
    model, unit, low = joint["data"]()
    ctx.prec = 384
    # Cell (0,0) has the phase origin as a corner.
    levels = {0: joint["neutral"]()}
    for q in range(1, 7):
        levels[q] = joint["heights"](2**40, 0, 0, q)
    assert all(levels[q][2] < 9 < levels[q][3] for q in model["charges"])
    rows = joint["prior"]["rows_of"](model, levels)
    e, s = arb("127.93"), arb(".23129")
    t, v = e * (3 - 8*s)/5, e*s
    left, right = arb("30.21"), arb("30.33")
    slope, _ = joint["cells"]["derivative_bounds"](model, rows, low, left, right)
    assert slope > 0

    def project(direction, initial, scale):
        return joint["prior"]["projected"](model, rows, low, direction, initial, scale, 1, 76)

    def extra(scale):
        return joint["coset"]["exposure"](model, levels[5], unit, low, scale, 5)

    def gap(scale):
        return project((1,-1,0), t, scale) + extra(scale)

    root = joint["coset"]["bisect"](left, right, gap, 32)
    inverse = -project((0,-1,1), -v, root) + extra(root)/2
    common = project((0,1,0), v, root) + 3*extra(root)/2
    assert left < root < right
    assert 1/arb(".119") < inverse < 1/arb(".117")
    assert common > 30
    print("scale", root.str(11), "strong input", (1/inverse).str(11))
    print("common inverse coupling", common.str(11), "lower bound on slope", slope.lower().str(8))


if __name__ == "__main__":
    verify()
