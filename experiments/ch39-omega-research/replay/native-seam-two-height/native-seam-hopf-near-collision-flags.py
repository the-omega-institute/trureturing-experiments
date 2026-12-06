"""Check the constant-error near-collision decoder with reliable flags."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


if __name__ == "__main__":
    ctx.prec = 160
    root = Path(__file__).resolve().parent
    prior = run_path(str(root / "native-seam-hopf-flag-minimax.py"), run_name="__main__")
    chi = prior["chi"]
    width = arb(".0005")
    error = arb(".0005")
    reference = (1000, 20, 28)
    norm = arb(dot(reference, reference)).sqrt()
    coordinates = [tuple(sign if i == j else 0 for i in range(3))
                   for j in range(3) for sign in (-1, 1)]
    diagonals = []
    for i, j in combinations(range(3), 2):
        for a, b in product((-1, 1), repeat=2):
            diagonals.append(tuple((arb(a) if k == i else arb(b) if k == j else arb(0))/arb(2).sqrt()
                                   for k in range(3)))
    readings = sorted(dot(reference, v)/norm for v in coordinates+diagonals)
    assert len(readings) == 18
    assert readings[0] < -chi-2*width
    assert all(value > -chi+2*width for value in readings[1:])
    assert all(right-left > 2*(2*width+error) for left, right in zip(readings[1:], readings[2:]))
    derivatives = [abs(arb(2).sqrt()*(a*reference[j]-b*reference[i]))/norm
                   for i, j in combinations(range(3), 2) for a, b in product((-1, 1), repeat=2)]
    assert min(derivatives)-4*width > 1/arb(108)

    cutoff_angle = (-chi).acos()
    assert 0 < cutoff_angle-2*width < cutoff_angle+2*width < arb.pi()
    assert (3*arb.pi()/16-2*width).sin() > 1/arb("1.81")
    assert ((3*arb.pi()/16).cos()-(3*arb.pi()/16).sin())/2 > 2*(2*width+error)
    assert ((arb.pi()/8).cos()-(arb.pi()/8).sin())/2 > 2*(2*width+error)
    assert arb(".5")+2*width < chi
    assert arb(".5")+2*width+arb(".001") < chi
    assert all(value > -chi+2*width+arb(".001") for value in readings[1:])
    assert readings[0] < -chi-2*width-arb(".001")
    # The near-center threshold splits the two labels if the independent
    # uncertainty of the cutoff is smaller than this strict slope bound.
    assert 2*(cutoff_angle+2*width).sin() > arb("1.36")
    print("All 18 input centers separate, with exactly one flagged coordinate axis.")
    print("At width 0.0005 and signed error 0.0005, three reads recover every label arbitrarily close to collision.")
    print("The same decoder works with cutoff uncertainty at most 1.36 times the angular buffer.")
