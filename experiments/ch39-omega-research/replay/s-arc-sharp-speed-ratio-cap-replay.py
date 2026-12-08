"""Enclose the baseline integral and the asymptotic speed-ratio constant."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from sympy import Rational, simplify, symbols


shared = run_path(str(Path(__file__).with_name("s-arc-bounded-independent-clock-replay.py")))
Interval, iv, scale, pi = (shared[name] for name in ("Interval", "iv", "SCALE", "pi"))
C, P, A = symbols("C P A", nonnegative=True)
H = (1+C)**2/4
B = 1-C**2
assert simplify((1-H)/3-(1-C)*(C+3)/12) == 0
assert simplify(((1-H)/3-B**2/4)-C*(1-C)*(3*C**2+3*C-2)/12) == 0
assert simplify((P*A+P**2*(1+C)/2)-P*(A+P*(1+C)/2)) == 0

panels = 8192
total = iv(0)
for index in range(panels):
    x = Interval(index*scale//panels, (index+1)*scale//panels)
    x_squared = x.square()
    denominator = 1+x_squared.square()
    raw = 2*x_squared/denominator
    cayley = Interval(raw.lo, min(scale, raw.hi))
    half_root = (1-x_squared)/denominator.sqrt()
    coefficient = ((cayley+3)/12).sqrt()
    rate = half_root*(3*cayley.square()+3*cayley-2)/(12*(coefficient+half_root*(1+cayley)/2))
    height_offset = cayley*(2+cayley)/12
    integrand = 4*(rate.square()+height_offset).sqrt()/(1+x_squared)
    total += integrand

baseline = total/panels
deficit = pi/2-baseline
constant = 3*deficit.square()/128
assert iv("0.936").hi < baseline.lo < baseline.hi < iv("0.938").lo
assert iv("0.00938").hi < constant.lo < constant.hi < iv("0.00946").lo

coefficient = Rational(3, 2) / 8**2
assert coefficient == Rational(3, 128)
print("PASS. Sharp speed-ratio constant lies in [",
      Fraction(constant.lo, scale), ",", Fraction(constant.hi, scale), "].")
