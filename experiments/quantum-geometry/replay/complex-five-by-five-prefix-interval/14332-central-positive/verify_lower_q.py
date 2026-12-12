"""Replay R283's closed lower-q cell with python3 -IBS verify_lower_q.py.

The interval order is y, f, q, L. The directed latitude floor applies
at trial 3583/250 under the central raw complex Gram crossing guards.
The cell covers both orders of the full physical shifted-deficit square.
"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


CELL = (
    (F(67, 200), F(273, 800)),
    (F(27, 5000), F(11, 2000)),
    (F(2, 5), F(11, 25)),
    (F(3, 500), F(47, 4000)),
)
R283_BRACKET = [223362402, 223362403]
R283_TREE = "a9a69b73563424afe7cf665f3f31b2c85d4f5ff539e68d5c2d6f54d63b28e7a9"


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")

    central = run_path(str(Path(__file__).with_name("verify.py")))
    core, connected, _ = central["load_sources"]()
    y, f, q, slack = CELL

    # Check the inherited guards on the enclosing all-slack cell.
    assert 0 < slack[0] < slack[1]
    margins = central["guard_margins"](core, connected, (y, f, q, (F(0), slack[1])))
    assert margins["strict_trace_lower"] == F(1593, 40000)

    boxes = tuple(tuple((axis[0], axis[-1]) for axis in grid)
                  for grid in central["KNOTS"])
    union = central["compose"](boxes)
    high_f = union["high_f"]
    seam = central["intersection"](CELL, high_f)
    assert seam == (y, f, (q[1], q[1]), slack) and q[1] == high_f[2][0]
    assert q[1] < union["broad"][2][0]

    cover = central["cover"](core, connected, CELL, minimum=1)
    assert cover["weakest"]["bracket_1e12"] == R283_BRACKET
    assert cover["weakest"]["normalized_deficits"] == central["DEFICITS"]
    assert cover["positive_leaves"] == 1 and cover["outside_ordered_leaves"] == 0
    assert cover["max_depth"] == 0 and cover["tree_sha256"] == R283_TREE

    print(central["encode"](dict(
        trial=central["TRIAL"],
        marked_square=central["MARK"],
        floor_scale=central["SCALE"],
        coordinate_order=["y", "f", "q", "L"],
        strict_trace_lower=margins["strict_trace_lower"],
        central_high_f_face=seam,
        certificate=cover,
    ), indent=2))


if __name__ == "__main__":
    main()
