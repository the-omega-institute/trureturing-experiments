"""Exact first-variation examples under a periodic material map."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

PINS = {
    "radiation-null-foot-area-clock":
        "2bef4f15f3bac4b32633d53e354d0cbe652ab6f70fcfd9ce8cf6d3f91c93002c",
}

def check_pins():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().sources
    for name, digest in PINS.items():
        path = root / name / "README.md"
        assert sha256(path.read_bytes()).hexdigest() == digest, path

def signed_variation(a, b, expansion, scale):
    """Periodic affine velocities on each half with a positive jump at zero."""
    # v(x)=a-b*x on (0,1), v(x)=-a-b*x on (-1,0).
    # The seam has jump 2(b-a), zero for b=a.
    cusp_atom = 2*a
    seam_atom = 2*(b-a)
    diffuse = expansion-b
    assert 2*diffuse+cusp_atom+seam_atom == 2*expansion

    # Tests against continuous periodic piecewise linear hats.
    # Integral of the constant diffuse density against this hat is one.
    for left, right in ((Q(0),Q(1)),(Q(1),Q(0)),(Q(2),Q(-1))):
        test_mass = left+right
        derivative_term = -b*test_mass+cusp_atom*right+seam_atom*left
        # Direct integration of -phi' v on each half.
        integral_right = (right-left)*(a-b/2)
        integral_left = -(right-left)*(-a+b/2)
        assert derivative_term == integral_right+integral_left
        assert scale*(expansion*test_mass+derivative_term) == scale*(
            diffuse*test_mass+cusp_atom*right+seam_atom*left)

    # A positive expansion can coexist with negative diffuse variation.
    return scale*cusp_atom, scale*diffuse

def main():
    check_pins()
    count=0
    for a in (Q(1,4), Q(1,2),Q(3,4)):
        for b in (a,Q(7,8)):
            for expansion in (Q(1,8),Q(1,2),Q(1)):
                for scale in (Q(1,3),Q(2)):
                    atom,diffuse=signed_variation(a,b,expansion,scale)
                    assert atom>0
                    assert (diffuse<0)==(b>expansion)
                    count+=1
    print(f"{count} signed-measure fixtures passed")

if __name__ == "__main__":
    main()
