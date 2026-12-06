"""Certify the stronger three-read error budget and planar output geometry."""

from pathlib import Path
from runpy import run_path

from flint import arb


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    intrinsic = run_path(str(root / "native-seam-hopf-intrinsic-recovery.py"), run_name="__main__")
    recovery = intrinsic["recovery"]
    native = recovery["native"]
    multiply, conjugate = native["multiply"], native["conjugate"]
    checked = 0
    for direction, rays in recovery["pooled"].items():
        if intrinsic["is_axis"](direction):
            continue
        for address in set.intersection(*rays.values()):
            left, _ = native["LETTERS"][address]
            normal = multiply(multiply(left, (0, *direction)), conjugate(left))[1:]
            images = {recovery["output"](ray, address) for ray in rays}
            assert len(images) == 4 and sum(intrinsic["is_axis"](image) for image in images) == 2
            assert all(not native["dot"](normal, image) for image in images)
            assert all(tuple(-coordinate for coordinate in image) in images for image in images)
            checked += 1
    assert checked == 384

    radius = arb.pi()/8-intrinsic["theta"]
    half_width = 4*radius
    bound = arb(".033")
    assert radius < bound
    slope = arb(".55")
    assert arb("1.99")*(3*arb.pi()/16).sin() > 2*slope
    direct = arb.pi()/8-half_width
    reflected = arb.pi()/16-half_width
    assert direct+2*bound < arb(".33") and reflected > 0
    assert (1-arb(".33")**2/6)**2 > arb(".95")
    assert arb(".95")*(2*(direct+reflected)+8*bound) < 2*slope
    assert arb(".95")*(direct+2*bound)*(reflected+2*bound) > 2*slope*bound
    assert (2*arb(".6")-arb(".8"))/(2*arb(5).sqrt()) > 4*slope*bound
    assert (2*arb(".6")-1/arb(2).sqrt())/arb(5).sqrt() > 2*slope*bound

    cosine, sine = (arb.pi()/8).cos(), (arb.pi()/8).sin()
    drift_and_report = (2+slope)*bound
    assert sine > 2*drift_and_report and (cosine-sine)/2 > 2*drift_and_report
    assert arb(".5")+2*bound < intrinsic["cutoff_magnitude"]
    print("All 384 planar input/gate cases give two orthogonal antipodal pairs.")
    print("Three reads recover the label at signed-overlap error <= 0.55 times the angular buffer.")
