"""Exact replay of the 279-query common-report coupling certificate."""
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, lcm
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Assertions must be enabled")
sys.set_int_max_str_digits(0)
A, B, S = F(14, 125), F(6, 125), F(52363, 10**9)
L, TAU = F(900720068887219, 18014398509481984), F(1, 20)
LOWER = F("49.23797569")
UPPER = F("52.3621827026549477341293601611934819559044445013573518336983010466568175858982184")
BORN = Path(__file__).resolve().with_name("flat-product-phase-product-converse.py")
BORN_SHA = "e188956a300e2a9c5b69524b896bf919039576683909541376dbd981dcef4397"
CAP, PREFIX, SUFFIX = 279, 277, 2
assert PREFIX + SUFFIX == CAP
EXPECTED_TAIL_HASHES = {
    "P": "bb9e23c4b45ec0cbe50944ceb471287e6ef3f6d7493298e2fa772a13b2a2e58b",
    "R": "19627b74d737f19438482b50b34080ed1c034e162ba42887ff3b199342d8ff46",
    "P_tie": "2989166b9b3e5ac29af701153ad6e69bb9bdafbfa69e315d00d82ce6da5fe440",
    "R_tie": "f187d1932c598a0316f82f95aff7fdc4abadf6f031322af0c8d2300118a15468",
}

def floor_ceiling(q, grid):
    scaled = q * grid
    return [scaled.__floor__(), scaled.__ceil__()]

def decimal_text(q, digits=86):
    body = str(abs(q.numerator) * 10**digits // q.denominator).rjust(digits+1, "0")
    return ("-" if q < 0 else "") + body[:-digits] + "." + body[-digits:]

def check_geometry():
    assert sha256(BORN.read_bytes()).hexdigest() == BORN_SHA
    g = run_path(str(BORN))
    ports = tuple(product(range(5), repeat=2))
    fixtures = tuple(product((-1,1), repeat=4))
    distances = []
    for x, y, c in product((-1,1), repeat=3):
        pair = [(x,y,c,z) for z in (-1,1)]
        matrices = [g["density"](f) for f in pair]
        for a, b in ports:
            left, right = g["basis"](a), g["basis"](b)
            rows = [tuple(g["born"](rho,left[i][0],right[j][0]) for i,j in ports)
                    for rho in matrices]
            assert all(min(row) > 0 and sum(row) == 1 for row in rows)
            distances.append(sum(abs(a0-b0) for a0,b0 in zip(*rows)) / 2)
    assert len(fixtures) == 16 and len(distances) == 200
    assert max(distances) == F(8,125)
    assert sum(d == F(8,125) for d in distances) == 8
    assert all(d in (0,F(8,125)) for d in distances)
    return max(distances)

def pow_table(base, n):
    out = [1]
    for _ in range(n):
        out.append(out[-1] * base)
    return out

def count_tail(n, m, prefix_rows, suffix_rows, theta, tie_counts=None):
    """Complementary strict and tie counts by integer cross-products."""
    base = lcm(*(p.denominator for row in prefix_rows + suffix_rows for p in row))
    pa, qa, pb, qb = (tuple(int(base * x) for x in row) for row in prefix_rows + suffix_rows)
    assert all(sum(row) == base and min(row) > 0 for row in (pa, qa, pb, qb))
    assert pa[2] == qa[2] and pb[2] == qb[2]
    p_prefix = [pow_table(x,n) for x in pa]
    q_prefix = [pow_table(x,n) for x in qa]
    p_suffix = [pow_table(x,m) for x in pb]
    q_suffix = [pow_table(x,m) for x in qb]
    donor = F(pa[0],qa[0])
    dnum, dden = pow_table(donor.numerator,n), pow_table(donor.denominator,n)
    recipient = F(pa[1],qa[1])
    assert recipient == F(pb[1],qb[1])
    assert 0 < donor < 1 < recipient and F(pb[0],qb[0]) < 1
    rnum = pow_table(recipient.numerator,n+m)
    rden = pow_table(recipient.denominator,n+m)
    last_donor = F(pb[0],qb[0])
    lnum = pow_table(last_donor.numerator,m)
    lden = pow_table(last_donor.denominator,m)
    if tie_counts is not None:
        tie_i,tie_j = tie_counts
        assert theta == donor**tie_i*recipient**tie_j
    strict_cells = 0
    ties = []
    tails = [0,0,0,0]
    for j in range(n+1):
        edges = []
        for d in range(m+1):
            for u in range(m-d+1):
                if tie_counts is None:
                    a = rnum[j+u]*lnum[d]*theta.denominator
                    b = rden[j+u]*lden[d]*theta.numerator
                    def difference(i):
                        return a*dnum[i]-b*dden[i]
                else:
                    idx = j+u-tie_j
                    a = (rnum[idx] if idx >= 0 else rden[-idx])*lnum[d]
                    b = (rden[idx] if idx >= 0 else rnum[-idx])*lden[d]
                    def difference(i):
                        idx = i-tie_i
                        if idx >= 0:
                            return a*dnum[idx]-b*dden[idx]
                        return a*dden[-idx]-b*dnum[-idx]
                lo, hi = 0, n-j+1
                while lo < hi:
                    mid = (lo+hi)//2
                    if difference(mid) > 0:
                        lo = mid+1
                    else:
                        hi = mid
                assert lo == 0 or difference(lo-1) > 0
                assert lo > n-j or difference(lo) <= 0
                strict_cells += lo
                factor = comb(m,d)*comb(m-d,u)
                pw = factor*p_suffix[0][d]*p_suffix[1][u]*p_suffix[2][m-d-u]
                qw = factor*q_suffix[0][d]*q_suffix[1][u]*q_suffix[2][m-d-u]
                edges.append((lo,pw,qw))
                if lo <= n-j and difference(lo) == 0:
                    ties.append([lo,j,d,u])
                    coeff = comb(n,j)*comb(n-j,lo)*p_prefix[2][n-j-lo]
                    tails[2] += coeff*p_prefix[0][lo]*p_prefix[1][j]*pw
                    tails[3] += coeff*q_prefix[0][lo]*q_prefix[1][j]*qw
        wanted = {i for i,_,_ in edges}
        partial = {0:(0,0)}
        mp = mq = 0
        coeff = comb(n,j)
        for i in range(max(wanted)):
            factor = coeff*p_prefix[2][n-j-i]
            mp += factor*p_prefix[0][i]*p_prefix[1][j]
            mq += factor*q_prefix[0][i]*q_prefix[1][j]
            if i+1 in wanted:
                partial[i+1] = (mp,mq)
            coeff = coeff*(n-j-i)//(i+1)
        for edge,pw,qw in edges:
            mp,mq = partial[edge]
            tails[0] += pw*mp
            tails[1] += qw*mq
    den = base**(n+m)
    hashes = {label: sha256(str(v).encode("ascii")).hexdigest()
              for label,v in zip(("P","R","P_tie","R_tie"), tails)}
    return tuple(F(x,den) for x in tails), strict_cells, ties, hashes

def source_rows(donor, r):
    return ((donor-S,B+S,1-donor-B),(donor-r,B+r,1-donor-B))

def self_check_tail():
    r = F(52,10**6)
    pref, suff = source_rows(A,r), source_rows(B,r)
    y = pref[0][1]/pref[1][1]
    grouped, *_ = count_tail(3,2,pref,suff,y)
    brute = [F(0)]*4
    for word in product(range(3),repeat=5):
        p = q = F(1)
        for t,s in enumerate(word):
            rows = pref if t < 3 else suff
            p *= rows[0][s]
            q *= rows[1][s]
        if p > y*q:
            brute[0] += p
            brute[1] += q
        if p == y*q:
            brute[2] += p
            brute[3] += q
    assert grouped == tuple(brute)
    assert count_tail(3,2,pref,suff,y,(0,1))[0] == tuple(brute)

def replay(ppm, flip_tv):
    assert LOWER <= ppm <= UPPER
    r = ppm/10**6
    assert 0 < r < S < B
    pre, end = source_rows(A,r), source_rows(B,r)
    x,y = pre[0][0]/pre[1][0], pre[0][1]/pre[1][1]
    assert 0 < end[0][0]/end[1][0] < x < 1 < y
    theta = x**27*y**19
    assert 1 < y**7 < theta < y**8
    beta = 1-flip_tv-2*r
    extra = 2*(B+r)
    alpha = beta-extra
    assert 0 < alpha < beta < 1
    charges = [(theta-y**j)*comb(CAP,j)*alpha**(CAP-j)*extra**j/2 for j in range(8)]
    charge = sum(charges)
    assert all(c > 0 for c in charges)

    (pt,rt,pz,rz), cells, ties, hashes = count_tail(PREFIX,SUFFIX,pre,end,theta,(27,19))
    assert pz == theta*rz and pz > 0
    if ppm == UPPER:
        assert cells == 153923
        assert ties == [[27,17,0,2],[27,18,0,1],[27,19,0,0]]
        assert hashes == EXPECTED_TAIL_HASHES
    gap = L-pt-theta*(TAU-rt)
    excess = (gap+charge)/theta
    return {
        "radius_ppm_exact_decimal_truncated_to_86_places": decimal_text(ppm),
        "radius_raw": str(r),
        "distance_below_recorded_upper_ppm": str(UPPER-ppm),
        "strict_cells": cells, "tie_cells": ties, "tail_integer_sha256": hashes,
        "charge_grid_1e80": floor_ceiling(charge,10**80),
        "source_gap_grid_1e82": floor_ceiling(gap,10**82),
        "risk_excess_over_one_twentieth_grid_1e80": floor_ceiling(excess,10**80),
        "risk_floor_grid_1e80": floor_ceiling(TAU+excess,10**80)[0],
        "certifies_above_one_twentieth": excess > 0,
    }

def main():
    flip = check_geometry()
    self_check_tail()
    probes = [F(arg) for arg in sys.argv[1:]]
    if not probes:
        probes = [
            LOWER, F(52), UPPER - F(1, 10**18), UPPER - F(5, 10**19), UPPER,
            UPPER - F(3249, 10**21), UPPER - F(3250, 10**21),
        ]
    results = [replay(radius, flip) for radius in probes]
    if len(sys.argv) == 1:
        assert not results[0]["certifies_above_one_twentieth"]
        assert not results[1]["certifies_above_one_twentieth"]
        assert results[4]["certifies_above_one_twentieth"]
        assert results[5]["certifies_above_one_twentieth"]
        assert not results[6]["certifies_above_one_twentieth"]
    print(json.dumps({
        "horizon": {"paid":CAP,"prefix":PREFIX,"terminal":SUFFIX,"flag_cutoff":7},
        "checked_Born_pairs_and_settings": 200,
        "maximum_z_flip_Born_fine_tv": str(flip),
        "small_word_exhaustive_crosscheck": "pass",
        "probes": results,
    },sort_keys=True))

if __name__ == "__main__":
    main()
