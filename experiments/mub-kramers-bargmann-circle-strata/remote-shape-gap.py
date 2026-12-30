from fractions import Fraction as F
# For 0<g<=1/2 and eps<=g^6/M, verify each homogeneous inequality at maximum g=1/2.
G=F(1,2); M=10**6
assert G**4/M<F(1,16)     # eps<g²/16
assert 4*G**5/M<1        # 4eps<g
assert 96*G**4/M<F(1,8) # 2delta<1/8
assert 4*G+192<200       # ideal component error
assert 3200*G**3/M<1     # ideal distinct
assert F(2,3)**2<F(3,4)
assert F(4800,M)<F(1,128)
print('PASS exact all-anchor homogeneous stability bounds')
