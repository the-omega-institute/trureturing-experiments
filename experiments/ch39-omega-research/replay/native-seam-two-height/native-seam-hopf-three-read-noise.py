"""Check uniform error margins for the buffered three-read decoder."""

from pathlib import Path
from runpy import run_path

from flint import arb


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    intrinsic = run_path(str(root / "native-seam-hopf-intrinsic-recovery.py"), run_name="__main__")
    theta = intrinsic["theta"]
    collision_radius = arb.pi()/8-theta
    half_width = 4*collision_radius
    low = arb.pi()/4-half_width
    cutoff = intrinsic["cutoff_magnitude"]
    assert arb(0) < collision_radius < arb(".033")
    assert low.sin() > arb(".6") and low.cos() < arb(".8")
    assert arb(".5")+6*arb(".033")/200 < cutoff

    # Two distinct circle label ranges are separated both directly and
    # after reflection. The same-diagonal separation is at least 4*epsilon.
    reflected_clearance = arb.pi()/8-2*half_width
    assert reflected_clearance > arb(".12")
    assert arb.pi()/4-2*half_width > arb(".5")
    assert arb(".25").sin()*arb(".06").sin() > 2*arb(".033")/200
    assert (3*arb.pi()/16-half_width).sin() > arb(1)/3
    assert 2*arb(".6")/arb(5).sqrt() > arb(1)/3

    # sin(2*epsilon) >= 1.99*epsilon over the entire advertised range.
    assert 2-(arb(2)**3)*arb(".033")**2/6 > arb("1.99")
    assert arb("1.99")*arb(".06").sin() > arb(2)/200
    assert arb("1.99")*(arb.pi()/64).sin() > arb(14)/200
    assert (2*arb(".6")-arb(".8"))/(2*arb(5).sqrt()) > 4*arb(".033")/200
    print("On the buffered interval, signed errors <= epsilon/200 allow three-read label recovery and angle error <= 3 times the signed error.")
