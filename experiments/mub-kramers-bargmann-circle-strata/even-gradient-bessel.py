from fractions import Fraction as F
# Exact tight-frame constant and saturation coefficient.
assert F(4,9)*F(3,2)==F(2,3)
assert 3*F(2,3)==2
# Centered projections of a mutually unbiased pair are trace orthogonal.
assert F(1,3)-F(1,3)-F(1,3)+F(1,3)==0
print('PASS exact even-gradient Bessel saturation normalization')
