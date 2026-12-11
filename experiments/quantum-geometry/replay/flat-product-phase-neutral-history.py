"""Verify the exact 279-query converse charge from the all-neutral word."""

from fractions import Fraction as F
from hashlib import sha256
from math import comb, lcm
import json, sys
sys.set_int_max_str_digits(0)
assert __debug__
ppm = '52.3621827026549477341293601611934819559044445013573518336983010466568175858982184'
A, B, S = F(14,125), F(6,125), F(52363,10**9)
R = F(ppm)/10**6
L, tau = F(900720068887219,18014398509481984), F(1,20)
n = 277
assert F('52.36218270265494') < R*10**6 < F('52.36218270265496')
assert 0 < R < S < B
D = lcm(125,S.denominator,R.denominator)
Prow = [int(D*x) for x in (A-S,B+S,1-A-B)]
Rrow = [int(D*x) for x in (A-R,B+R,1-A-B)]
Psuffix = [int(D*x) for x in (B-S,B+S,1-2*B)]
Rsuffix = [int(D*x) for x in (B-R,B+R,1-2*B)]
assert all(sum(row)==D and min(row)>0 for row in (Prow,Rrow,Psuffix,Rsuffix))
assert Prow[2]==Rrow[2] and Psuffix[2]==Rsuffix[2]
x,y,z = F(Prow[0],Rrow[0]),F(Prow[1],Rrow[1]),F(Psuffix[0],Rsuffix[0])
assert x<1<y and z<1
theta = x**27*y**19
assert theta>1
def powers(base, count):
    result = [1]
    for _ in range(count):
        result.append(result[-1]*base)
    return result

jnum,jden = powers(y.numerator,n+2),powers(y.denominator,n+2)
inum,iden = powers(x.numerator,n),powers(x.denominator,n)
patterns = [(d,u,2-d-u) for d in range(3) for u in range(3-d)]
def suffix_weight(row, pattern):
    d,u,v = pattern
    return comb(2,d)*comb(2-d,u)*row[0]**d*row[1]**u*row[2]**v

p_suffix = [suffix_weight(Psuffix,pattern) for pattern in patterns]
r_suffix = [suffix_weight(Rsuffix,pattern) for pattern in patterns]
p_i,p_j,neutral,r_i,r_j = [powers(w,n) for w in (*Prow,*Rrow[:2])]
p_tail = r_tail = p_tie = r_tie = strict_cells = 0
ties = []
for j in range(n+1):
    # A strict tail at a fixed j is a prefix of the donor count i.
    # Check both adjacent counts with exact integer cross products.
    cutoffs = []
    for idx,(d,u,v) in enumerate(patterns):
        k = j+u-19
        numerator = (jnum[k] if k>=0 else jden[-k])*z.numerator**d
        denominator = (jden[k] if k>=0 else jnum[-k])*z.denominator**d
        def sign(i):
            k = i-27
            if k>=0:
                return numerator*inum[k]-denominator*iden[k]
            return numerator*iden[-k]-denominator*inum[-k]
        lo,hi = 0,n-j+1
        while lo<hi:
            mid = (lo+hi)//2
            if sign(mid)>0:
                lo = mid+1
            else:
                hi = mid
        i = lo
        assert i==0 or sign(i-1)>0
        assert i>n-j or sign(i)<=0
        cutoffs.append(i)
        strict_cells += i
        if i<=n-j and sign(i)==0:
            ties.append([i,j,d,u])
            factor = comb(n,j)*comb(n-j,i)*neutral[n-j-i]
            p_tie += factor*p_i[i]*p_j[j]*p_suffix[idx]
            r_tie += factor*r_i[i]*r_j[j]*r_suffix[idx]
    edges = set(cutoffs)
    partial = {0:(0,0)}
    p_mass = r_mass = 0
    coeff = comb(n,j)
    for i in range(max(edges)):
        factor = coeff*neutral[n-j-i]
        p_mass += factor*p_i[i]*p_j[j]
        r_mass += factor*r_i[i]*r_j[j]
        if i+1 in edges:
            partial[i+1] = p_mass,r_mass
        coeff = coeff*(n-j-i)//(i+1)
    for idx,i in enumerate(cutoffs):
        p_mass,r_mass = partial[i]
        p_tail += p_mass*p_suffix[idx]
        r_tail += r_mass*r_suffix[idx]

den = D**279
PT,RT,RZ = F(p_tail,den),F(r_tail,den),F(r_tie,den)
assert strict_cells==153923 and ties==[[27,17,0,2],[27,18,0,1],[27,19,0,0]]
assert RT<tau<RT+RZ and F(p_tie,r_tie)==theta
assert PT<L<PT+F(p_tie,den)
source_gap = L-PT-theta*(tau-RT)
# Bound P(3^279) g(3^279) using the all-neutral raw reference measure.
N = F(17,25)
n3_prefix = min(N,(N-A)/(1-A-B))
n3_suffix = min(N,(N-B)/(1-2*B))
assert (n3_prefix,n3_suffix)==(F(71,105),F(17,25))
common_mass = (1-A-B)**n*(1-2*B)**2*n3_prefix**n*n3_suffix**2/2
assert common_mass == F(71,125)**277*F(1921,3125)**2/2
charge = (theta-1)*common_mass
excess = (source_gap+charge)/theta
assert source_gap<0<source_gap+charge
assert F(162,10**78)<excess<F(163,10**78)
def enclosure(q, scale):
    floor = q.numerator*scale//q.denominator
    assert F(floor,scale)<q<F(floor+1,scale)
    return [floor,floor+1,scale]
def hashnum(n):
    return sha256(str(n).encode('ascii')).hexdigest()
report = {
    'ppm':ppm,
    'radius_raw':str(R),
    'strict_cells':strict_cells,
    'tie_cells':ties,
    'common_denominator_base':str(D),
    'common_denominator_power':279,
    'tail_integer_sha256':{label:hashnum(value) for label,value in
        [('P',p_tail),('R',r_tail),('P_tie',p_tie),('R_tie',r_tie)]},
    'theta_minus_one_interval':enclosure(theta-1,10**23),
    'target_strict_tail_interval':enclosure(RT,10**23),
    'target_tail_plus_tie_interval':enclosure(RT+RZ,10**23),
    'source_gap_interval':enclosure(source_gap,10**82),
    'physical_charge_interval':enclosure(charge,10**82),
    'physical_excess_interval':enclosure(excess,10**82),
    'exact_physical_excess_num_den_sha256':[hashnum(excess.numerator),hashnum(excess.denominator)]
}
print(json.dumps(report,sort_keys=True))
