from fractions import Fraction as F
from math import comb

def binomial_mass(n, p, indices):
    a, b = p.numerator, p.denominator
    return F(sum(comb(n, k)*a**k*(b-a)**(n-k) for k in indices), b**n)

u = F(39,64)
lo, hi = F(5238231804,10**10), F(5238231805,10**10)
uniform_error = binomial_mass(724,u,range(411))
area_error_upper = binomial_mass(724,hi,range(411,725))
assert uniform_error < F(9994,10**6) and area_error_upper < F(9920,10**6)

z = (F(1,100)-binomial_mass(723,u,range(410)))/binomial_mass(723,u,[410])
assert 0 < z < 1
best_error_lower = binomial_mass(723,lo,range(411,724))+(1-z)*binomial_mass(723,lo,[410])
assert best_error_lower > F(100813,10**7)
print(float(uniform_error),float(area_error_upper),float(best_error_lower))
