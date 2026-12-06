"""Change the relative reflection signs while preserving both prime margins."""
from fractions import Fraction
from pathlib import Path
import runpy

prefix = runpy.run_path(str(Path(__file__).with_name("native_pulse_prefixes.py")))
d = prefix["counts"]
n = len(prefix["rows"])
def swap_left(k):
    i, j = divmod(k, 8)
    return (7-i)*8+j
linear = [(Fraction(v+d[swap_left(k)], 2), Fraction(v-d[swap_left(k)], 2))
          for k,v in enumerate(d)]
near = {8*i+j for i in (2,5) for j in (0,7)}
for k, (intercept, slope) in enumerate(linear):
    if k in near:
        assert intercept == 18 and abs(slope) == 37
    elif prefix["limit"][k] == 0:
        assert intercept == slope == 0
    else:
        assert abs(intercept)>abs(slope)
# Each absolute value is affine between the only roots. Equality at all endpoints
# verifies the formula throughout the interval, including both kinks.
for c in (-1,-Fraction(18,37),0,Fraction(18,37),1):
    advantage = sum(abs(intercept+c*slope) for intercept,slope in linear)/(8*n)
    assert advantage == Fraction(119,2500)+Fraction(max(37*abs(c)-18,0),200000)
print("Only address class with a sign change:",sorted(divmod(k,8) for k in near))
print("Threshold for relative reflection correlation:",Fraction(18,37))
