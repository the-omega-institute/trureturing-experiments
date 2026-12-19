# Side conditions of the one-beat lemma (published page, section 7, second constant group) in exact rationals,
# checked at the right end cbar of a segment (all quantities are monotone in c, as stated there):
#   (S1) b>=1/2, bs<=b, g>1, lam^2>=12, 12-21c^2>0, 48-138c^2>0
#   (S2) 2-g(1+4c^2)>0, 1-4gc^2>0
#   (S3) b(1-c^2) - k c^3 (1-c)^2 sqrt(4+L_Q)/2 > 0
#   (S4') 1 - c^2(4+L_Q) >= 0
#   (S5) h_i>0, h12 dyadic
#   s_max = L_Q(1+c^2(4+L_Q))/(4+L_Q-bs/b) < 1/2,  z_max - bs/b = 4+L_Q-bs/b > 0
# L_Q(c) = (B+sqrt(B^2+36c^2 A))/(2A) - 4, A=12-21c^2, B=48-30c^2, with a rational upper bound for the square root.
# The published side condition s'_max<1/2 is replaced by the per-box check 1-2 s'^+ > 0 inside the certificate.
# Usage: python3 sidecond.py cbar b bs k g h2 h3 h4list h5list
import sys
from fractions import Fraction as Fr
from math import isqrt
D = 10 ** 40
def sqrt_up(q): return Fr(isqrt(q.numerator * D * D // q.denominator) + 1, D)
def sqrt_dn(q): return Fr(isqrt(q.numerator * D * D // q.denominator), D)
def dy(q): d = q.denominator; return d & (d - 1) == 0
c, b, bs, k, g = (Fr(a) for a in sys.argv[1:6]); h2, h3 = Fr(sys.argv[6]), Fr(sys.argv[7])
h4 = [Fr(a) for a in sys.argv[8].split(",")]; h5 = [Fr(a) for a in sys.argv[9].split(",")]
lam = Fr(4); c2 = c * c
A = 12 - 21 * c2; B = 48 - 30 * c2
LQ = (B + sqrt_up(B * B + 36 * c2 * A)) / (2 * A) - 4          # upper bound
LQdn = (B + sqrt_dn(B * B + 36 * c2 * A)) / (2 * A) - 4        # lower bound (for display)
res = []
def rec(name, val, ok): res.append((name, val, ok))
rec("S1 b>=1/2", b, b >= Fr(1, 2)); rec("S1 bs<=b", bs, bs <= b); rec("S1 g>1", g, g > 1); rec("S1 lam^2>=12", lam * lam, lam * lam >= 12)
rec("S1 12-21c^2", 12 - 21 * c2, 12 - 21 * c2 > 0); rec("S1 48-138c^2", 48 - 138 * c2, 48 - 138 * c2 > 0)
rec("S2 2-g(1+4c^2)", 2 - g * (1 + 4 * c2), 2 - g * (1 + 4 * c2) > 0); rec("S2 1-4gc^2", 1 - 4 * g * c2, 1 - 4 * g * c2 > 0)
s3 = b * (1 - c2) - k * c ** 3 * (1 - c) ** 2 * sqrt_up(4 + LQ) / 2; rec("S3 lhs-rhs", s3, s3 > 0)
s4 = 1 - c2 * (4 + LQ); rec("S4' 1-c^2(4+L_Q)", s4, s4 >= 0)
rec("S5 h>0", min([h2, h3] + h4 + h5), min([h2, h3] + h4 + h5) > 0); rec("S5 h12=1+h2 dyadic", 1 + h2, dy(1 + h2))
smax = LQ * (1 + c2 * (4 + LQ)) / (4 + LQ - bs / b); rec("s_max", smax, smax < Fr(1, 2))
zm = 4 + LQdn - bs / b; rec("z_max-bs/b", zm, zm > 0)
print("cbar=%s b=%s bs=%s k=%s g=%s : L_Q in [%.8f, %.8f]" % (c, b, bs, k, g, float(LQdn), float(LQ)))
for n, v, ok in res: print("  %-22s %-14.8g %s" % (n, float(v), "ok" if ok else "VIOLATED"))
print("  all side conditions:", "ok" if all(o for _, _, o in res) else "VIOLATED")
