"""Check the two-level inverse-moment inference using exact rational arithmetic."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

NORMAL_SHA = "db0b1415c826be6752863d606d7e6353e3f67d5baea0f77104c328c0d80877fd"
RADIAL_SHA = "7cea4ab2b29151b4760b798161c139b128526b96e461611b043bafe9ed70f593"


def scale_fixture(cubic, opening, scale):
    center = 3*cubic/(4*opening)
    maximum = cubic*center**3/4
    assert -opening*center**4+cubic*center**3 == maximum
    cubic_scaled = cubic*scale**3
    opening_scaled = opening*scale**4
    center_scaled = 3*cubic_scaled/(4*opening_scaled)
    assert center_scaled*scale == center
    assert cubic_scaled*center_scaled**3/4 == maximum
    return maximum


def readout_fixture(offset, maximum, inner, left, right):
    a = 1/offset
    b = 1/(offset-maximum)
    weight = inner+left+right
    first = a*inner+b*(left+right)
    second = a*a*inner+b*b*(left+right)
    assert second-(a+b)*first+a*b*weight == 0
    assert (first-a*weight)/(b-a) == left+right


def spectral_gap_fixture(cubic, opening):
    K = 3*cubic/(4*opening)
    energy = Q(3)
    epsilon = Q(1, 5)
    b = 1/energy
    positive_separation = b-1/(energy+epsilon)
    assert positive_separation > 0
    for spectral_value in (energy+epsilon, 2*energy, 700*energy):
        assert abs(1/spectral_value-b) >= positive_separation
    for spectral_value in (energy-epsilon, energy/2, Q(1)):
        assert abs(1/spectral_value-b) >= 1/(energy-epsilon)-b
    def q(v):
        return energy+cubic*K**3/4+opening*v**4-cubic*v**3
    assert q(K) == energy
    for v in (-3*K, -K, -K/4, Q(0), K/2, 2*K):
        assert q(v) > energy
    assert q(-K) > q(Q(0))



def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    parser.add_argument("--normal", type=Path,
                        default=siblings/"radiation-four-standing-normal-integral/README.md")
    parser.add_argument("--radial", type=Path,
                        default=siblings/"radiation-four-standing-radial-centers/README.md")
    args = parser.parse_args()
    assert sha256(args.normal.read_bytes()).hexdigest() == NORMAL_SHA
    assert sha256(args.radial.read_bytes()).hexdigest() == RADIAL_SHA

    count = 0
    for cubic in (Q(1, 7), Q(2, 3), Q(5, 2)):
        for opening in (Q(2, 5), Q(5, 4), Q(9, 4)):
            spectral_gap_fixture(cubic, opening)
            for scale in (Q(1, 3), Q(4, 3), Q(7, 2)):
                maximum = scale_fixture(cubic, opening, scale)
                offset = maximum+2
                for weights in ((1, 0, 0), (0, 1, 1),
                                (Q(1, 7), Q(2, 5), Q(9, 11))):
                    readout_fixture(offset, maximum, *weights)
                    count += 1
    print(count, "exact scale and two-level inverse-moment checks")
    print("9 exact signed-ray and inverse spectral-gap fixtures")


if __name__ == "__main__":
    main()
