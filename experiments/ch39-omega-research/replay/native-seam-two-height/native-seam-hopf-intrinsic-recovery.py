"""Check the geometric premises of the three-acquisition decoder."""

from pathlib import Path
from runpy import run_path

from flint import arb


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    recovery = run_path(str(root / "native-seam-hopf-flagged-recovery.py"), run_name="__main__")
    theta = recovery["u"].atan()
    spread = 4*(arb.pi()/8-theta)
    assert 0 < spread < arb.pi()/8
    lower_angle = arb.pi()/4-spread
    assert 0 < lower_angle < arb.pi()/4 and lower_angle.sin() > arb(".6")
    cutoff_magnitude = -recovery["cutoff"]
    assert 1/arb(2).sqrt() < cutoff_magnitude
    assert 2/arb(10).sqrt() < cutoff_magnitude

    def is_axis(direction):
        return sum(not coordinate.is_zero for coordinate in direction) == 1

    native = recovery["native"]
    multiply, conjugate = native["multiply"], native["conjugate"]
    checked = 0
    for direction, rays in recovery["pooled"].items():
        if not is_axis(direction):
            continue
        for address in set.intersection(*rays.values()):
            left, _ = native["LETTERS"][address]
            input_axis = (0, *direction)
            normal = multiply(multiply(left, input_axis), conjugate(left))[1:]
            assert sum(bool(coordinate) for coordinate in normal) == 1
            images = {recovery["output"](ray, address) for ray in rays}
            assert len(images) == 8 and all(not is_axis(image) for image in images)
            assert all(not native["dot"](normal, image) for image in images)
            checked += 1
    assert checked == 192
    print("All 192 axial branch/gate cases have eight planar outputs. The pi/8 projection separates them throughout the open angle interval.")
