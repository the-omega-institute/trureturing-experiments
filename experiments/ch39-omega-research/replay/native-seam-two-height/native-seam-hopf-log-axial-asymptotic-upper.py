"""Verify strict invalid-arc witnesses around the first-read bisector."""
from pathlib import Path
from runpy import run_path

from flint import arb

data = run_path(str(Path(__file__).with_name("native-seam-hopf-log-axial-two-read.py")))
pi, chi, b, rho, T = (data[name] for name in ("pi", "chi", "b", "rho", "T"))
amplitude_floor = arb(".974")
angle_floor = arb(".752")
quarter = pi/4
d = pi/2-2*b
# For q>0, the positive reflected C1 candidate at 2*gamma has
# the same second projection as the negative C0 arc at
# t=pi-2*b-2*gamma. This point is strictly inside the full strip.
assert d > 0
assert pi-2*b-2*angle_floor < rho
# gamma-t = 3*gamma+2*b-pi is positive and increases with gamma.
assert 3*angle_floor+2*b-pi > 0
assert amplitude_floor*(quarter-d).cos() > chi
# For q<0, choose negative C0 and C1 offsets t and u=t+d,
# initially close to rho-d and rho. Both first projections are
# strictly invalid. Perturb inward to get an interior crossing.
assert rho-d>0
assert amplitude_floor*(quarter-(rho-d)).cos() > chi
assert amplitude_floor*(angle_floor+rho).sin() > chi
assert angle_floor+rho<pi/2

def slope(a,gamma):
    return a*gamma.sin()/(2*(1+a*gamma.cos()))

L_universal=slope(arb(1),quarter)
L_restricted=max(slope(amplitude_floor,quarter),slope(arb(1),angle_floor))
assert L_restricted<L_universal
coefficient=T*(1+T*T)/(2*L_restricted)
universal_coefficient=T*(1+T*T)/(2*L_universal)
assert coefficient>arb("45.79")
print("Excluded first-reference rectangle: a>=.974 and gamma>=.752")
print("Slope bound for asymptotically sharp policies outside rectangle:",L_restricted)
print("Improved liminf quadratic deficit coefficient:",coefficient)
print("Original symmetric-center upper quadratic deficit coefficient:",universal_coefficient)
