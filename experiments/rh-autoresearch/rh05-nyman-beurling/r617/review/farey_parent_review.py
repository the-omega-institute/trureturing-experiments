"""Independent exact finite audit of external-parent resonance.

This file deliberately imports no earlier or current owner checker. Finite
arithmetic is evidence for the displayed test cases, not Lean acceptance
or existence of an original fixed-level root pair.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNT = Counter()

def check(value, name):
    assert value, name
    COUNT[name] += 1

def floor(x):
    return x.numerator // x.denominator

def ceil(x):
    return -floor(-x)

def harmonic(k):
    return sum((F(1, j) for j in range(1, k+1)), F(0))

def row_integral(a, end, q, q0, m):
    if end <= a:
        return F(0)
    cuts = [a]
    cuts += [F(j, m) for j in range(floor(m*a)+1, ceil(m*end))]
    cuts += [end]
    total = F(0)
    for left, right in zip(cuts, cuts[1:]):
        j = floor(m*(left+right)/2)
        check(F(j, m) <= left < right <= F(j+1, m), 'exact_floor_cell')
        dl, dr = q+q0*left, q+q0*right
        # Integrate 1/d^3 and w/d^3 separately after u=d(w).
        int0 = (1/dl**2-1/dr**2)/(2*q0)
        int1 = ((-1/dr+q/(2*dr**2))-(-1/dl+q/(2*dl**2)))/q0**2
        total += 2*int1-F(2*j+1, m)*int0
    return total

def one_case(q, q0, k):
    check(q >= q0 >= 1, 'positive_integer_physical_weights')
    s = 4*k+1
    theta, eta = F(k, s), F(1, 4)
    a, b = theta-F(1,16*s*s), theta+F(1,8*s)
    ell = b-a
    da, db, de = q+q0*a, q+q0*b, q+q0*eta
    gap = ell/(da*db)
    N = ceil(1/(2*gap))
    M = floor(N/da)
    split = s-1
    H = harmonic(k)
    beta = (1/da+1/db)/2
    T = eta-a
    Q = q*s+q0*k
    Qe = 4*q+q0
    leftparent = F(k-1, 4*k-3)
    check(0 < leftparent or k == 1, 'proper_or_zero_left_parent')
    check(leftparent < a < theta < b < eta < 1, 'farey_parent_containment')
    check(s == (4*k-3)+4 and 1*(4*k-3)-4*(k-1) == 1, 'farey_mediant_certificate')
    check(Q == k*Qe+q, 'exact_physical_height')
    check(F(1,2) <= N*gap < 1, 'literal_global_cutoff')
    check(ceil(1/(s*max(theta-a,b-theta)))-1 == 7, 'first_separator_low_split_seven')
    check(14*ell < da and 7*db < N, 'first_separator_split_active_at_minimum_q')
    if k >= 2:
        check(7//s == 0, 'first_separator_harmonic_absent')
    check(split*4*T < 1, 'external_parent_no_crossing_split')
    check(split*db < N, 'external_split_active_everywhere')
    check(2*ell*split < F(1,4), 'active_split_geometric_margin')
    check(ell <= F(11,400) and db/da < F(11,10), 'uniform_distortion')
    # Enumerate every rational that could have physical height <= Q.
    candidates = set()
    for m in range(1, floor(F(Q,q))+1):
        for j in range(ceil(m*a), floor(m*b)+1):
            if gcd(j,m) != 1:
                continue
            u, v = m-4*j, (4*k-3)*j-(k-1)*m
            check(u > 0 and v > 0, 'positive_farey_coordinates')
            check(m == u*(4*k-3)+4*v and j == u*(k-1)+v, 'exact_farey_reconstruction')
            height = q*m+q0*j
            check(height >= Q, 'all_competing_physical_heights')
            if height == Q:
                check(F(j,m) == theta and u == v == 1, 'unique_minimum_height')
                candidates.add(F(j,m))
    check(candidates == {theta}, 'minimum_height_attained')
    residue = sum((F(1,4*j+3)-F(1,4*j+1) for j in range(k)), F(0))/2
    check(-F(1,2) < residue < 0, 'finite_residue_range')
    for w in [a,(a+b)/2,b]:
        direct = sum((F(2*(m*w-floor(m*w))-1,m) for m in range(1,split+1)), F(0))
        check(direct == residue+2*split*(w-eta)+H/4, 'external_parent_pointwise_profile')
    terms=[]
    truncated=0
    rational_boundary=0
    for m in range(1,M+1):
        end=min(b,(F(N,m)-q)/q0)
        if end < b:
            truncated += 1
        if end >= a and (m*end).denominator == 1:
            rational_boundary += 1
        check(m*da <= N, 'original_active_row_at_left')
        if end > a:
            check(m*(q+q0*end) <= N, 'original_height_at_row_end')
        terms.append(row_integral(a,end,q,q0,m)/gap)
    low,high=sum(terms[:split],F(0)),sum(terms[split:],F(0))
    drift=(1-de*beta)/q0
    check(low == beta*residue+2*split*drift+beta*H/4, 'complete_low_integral_identity')
    high_bound=db/(4*ell*da**2*split)
    check(abs(high) <= high_bound, 'complete_moving_high_error')
    check(1/(4*ell*split) <= F(25,11), 'high_error_scalar_constant')
    check(high_bound < F(5,2*q), 'high_error_uniform_constant')
    check(abs(beta*residue+2*split*drift) < F(1,q), 'exact_residue_and_drift_bound')
    check(0 < (beta-1/de)*H/4 < F(1,48*q), 'exact_external_physical_height_distortion')
    I=low+high
    check(abs(I-H/Qe) < F(4,q), 'full_external_parent_harmonic_theorem')
    return {'q':q,'q0':q0,'k':k,'s':s,'N':N,'rows':M,
            'truncated_rows':truncated,'rational_row_ends':rational_boundary,
            'Q_first':Q,'Q_external':Qe,'I':str(I),'center':str(H/Qe),
            'error':str(I-H/Qe),'bound':str(F(4,q))}

def physical_window():
    bandpath=ROOT/'r611/native_child.json'
    band=json.loads(bandpath.read_text())
    c=band['centers'][-1]
    q,q0=int(c['q']),int(c['qprev'])
    r=F(*map(int,c['r']))
    lo,hi=[F(*map(int,z)) for z in band['original_root_band']]
    inverse=lambda x:1/((1/(q*(x-r))-q0)/q)
    a0,b0=inverse(lo),inverse(hi)
    check(a0 < F(3,16) < F(79,400) < F(1,4) < b0,'same_retained_physical_tail_window')
    check(len(str(q))==1455 and len(c['q'])==1455,'original_denominator_preserved')
    return {'band_sha256':sha256(bandpath.read_bytes()).hexdigest(),
            'stage':c['stage'],'tail_contains_family':True,
            'original_root_equations_verified_for_family':False}

if __name__=='__main__':
    records=[]
    for q in [1,2,5,7,13]:
        for q0 in sorted({1,max(1,q//2),q}):
            for k in [1,2,3,5,8]:
                records.append(one_case(q,q0,k))
    output={'program_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
            'scope':'independent exact finite audit, not a Lean or original-root proof',
            'cases':records,'physical':physical_window(),
            'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
            'Lean_acceptance_claimed':False}
    (HERE/'farey_parent_review.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'cases':len(records),'total_assertions':sum(COUNT.values()),
                      'physical':output['physical']}))
