#!/usr/bin/env python3
"""Exact two-site Pauli purity and baseline frequency controls."""
from fractions import Fraction as Q
# Import only the mathematical functions from the companion verifier.
from pathlib import Path
p=Path(__file__).with_name('check-same-orientation.py')
exec(p.read_text().split('table=')[0])
def pur(A,j,k):
    sm=0
    for P in 'IXYZ':
        for R in 'IXYZ':
            s=((1<<j) if P in 'XY' else 0)|((1<<k) if R in 'XY' else 0)
            z=((1<<j) if P in 'YZ' else 0)|((1<<k) if R in 'YZ' else 0)
            v=expect(A,s,z,int(P=='Y')+int(R=='Y'))
            assert v[1]==0
            sm+=v[0]**2
    return Q(sm,4*(2*len(A))**2)
expected={4:(Q(55,128),Q(39,128)),5:(Q(207,512),Q(135,512)),
6:(Q(783,2048),Q(519,2048)),7:(Q(3567,8192),Q(2095,8192)),
8:(Q(15279,32768),Q(8199,32768))}
for n in range(4,12):
    A=ket(n,support(n));vals=pur(A,0,1),pur(A,0,2)
    assert vals[0]>vals[1]
    if n<=8:assert vals==expected[n]
for n in range(4,258):
    def freq(j,P):
        s,z,t=mask(n,j,P);return s^z
    assert [(P,R) for P in 'XYZ' for R in 'XYZ' if freq(0,P)==freq(1,R)]==[('Y','Z')]
    assert not [(P,R) for P in 'XYZ' for R in 'XYZ' if freq(0,P)==freq(2,R)]
    if n>=9:
        delta=Q(36,1<<n)
        assert (1-delta)**2>9*delta**2 and len(support(n))==8
print('PASS 8 exact physical pair purity panels; 254 baseline frequency comparisons; uniform perturbation gap exact in all sampled n>=9.')
