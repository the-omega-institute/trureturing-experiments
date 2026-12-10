"""Check the well-energy drift and scaled inverse bounds over rational fixtures."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

OUTER_SHA = "0f8ed9d8d0f261dc1df210359e9a50121063776514fb9a6bf6378df6172be46f"
CENTERS_SHA = "f36fea8ce99f02c4d9cf59b9b0e433bbcb5ae216103e3c7c1f0de6901c97b6b1"


def verify_local_drift(cubic, opening, gamma):
    center = 3*cubic/(4*opening)

    def forward(position):
        return -opening*position**4+cubic*position**3

    def derivative(position):
        return -4*opening*position**3+3*cubic*position**2

    curvature = -3*cubic*center
    assert derivative(center) == 0
    assert (1-gamma/2)*curvature < 0
    width = center*(1-gamma)/32
    for index in (-4, -1, 1, 4):
        increment = index*width
        position = center+increment
        axial = increment*derivative(position)+gamma*(forward(center)-forward(position))
        assert axial < curvature*increment**2/4
        assert -3+gamma+2*center/position < 0


def verify_inverse_bound(scale):
    # u stands for h^gamma, and lambda is above a fixed spectral gap.
    # Both the subleading error and the high-band squared inverse are kept.
    base, shift, gap = Q(2), Q(3), Q(1, 4)
    for defect in (gap, 2*gap, Q(2), Q(8)):
        energy = base+defect
        inverse = 1/(shift+defect/scale)
        assert energy*inverse**2 <= (base/gap**2+1/gap)*scale**2
    for defect in (Q(0), Q(1, 128), Q(1, 64)):
        inverse = 1/(shift+defect/scale)
        assert inverse/scale >= 1/(shift*scale+Q(1, 64))


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    parser.add_argument("--outer", type=Path,
                        default=siblings/"radiation-four-standing-outer-weight/README.md")
    parser.add_argument("--centers", type=Path,
                        default=siblings/"radiation-four-standing-center-projections/README.md")
    args = parser.parse_args()
    assert sha256(args.outer.read_bytes()).hexdigest() == OUTER_SHA
    assert sha256(args.centers.read_bytes()).hexdigest() == CENTERS_SHA

    for cubic in (Q(1, 4), Q(2, 3), Q(7, 5)):
        for opening in (Q(1, 2), Q(3, 4), Q(11, 6)):
            for gamma in (Q(1, 8), Q(1, 2), Q(7, 8)):
                verify_local_drift(cubic, opening, gamma)
    for scale in (Q(1, 16), Q(1, 256), Q(1, 4096)):
        verify_inverse_bound(scale)
    print("108 exact axial and normal drift checks")
    print("21 exact scaled inverse bounds")


if __name__ == "__main__":
    main()
