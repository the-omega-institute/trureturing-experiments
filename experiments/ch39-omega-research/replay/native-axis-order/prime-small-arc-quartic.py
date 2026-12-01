"""Two native references isolate the squared fourth coordinate of a shrinking route."""
from pathlib import Path
from runpy import run_path

from flint import arb, fmpq_mpoly_ctx


def verify_references():
    w, x, y, z = fmpq_mpoly_ctx.get(("w", "x", "y", "z")).gens()
    sin_length, cos_length = x + y, w - z

    def direct_minus_fair(reference_xy):
        common = w + reference_xy
        return ((common + z)**2 - (common - z)**2)/8

    plus = direct_minus_fair(x+y)
    minus = direct_minus_fair(-x-y)
    assert plus == (w+sin_length)*z/2 and minus == (w-sin_length)*z/2
    assert sin_length*(plus+minus) - cos_length*(plus-minus) == sin_length*z**2

    # Through degree four in L: expand (w+sin L)z/2 using a=Lt, b=L(1-t).
    t, = fmpq_mpoly_ctx.get(("t",)).gens()
    m = t*(1-t)
    z4 = -(t**3*(1-t) + t*(1-t)**3)/6
    w2 = -(t**2+(1-t)**2)/2
    assert (z4+w2*m)/2 == -m*(1-2*m)/3


def main():
    verify_references()
    prime = run_path(str(Path(__file__).with_name("prime-power-small-arc.py")))
    moments, remainder, mass, _, count = prime["resolvent_bounds"](2**20, 10)
    harmonic = prime["harmonic_mean"]
    quadratic = harmonic(moments, remainder, mass)
    mean_square = 6*harmonic(moments, remainder, mass, offset=1)/arb.pi()**2
    quartic = (2*mean_square-2*quadratic)/3
    assert count == 82267
    assert arb("0.08241472216") < quadratic < arb("0.08241472235")
    assert arb("0.03280942772") < mean_square < arb("0.03280942779")
    assert arb("-0.03307019642") < quartic < arb("-0.03307019625")
    print("two native references recover z² exactly")
    print(f"{count} prime powers: 0.03280942772 < E[m²] < 0.03280942779")
    print("-0.03307019642 < fourth coefficient < -0.03307019625")


if __name__ == "__main__":
    main()
