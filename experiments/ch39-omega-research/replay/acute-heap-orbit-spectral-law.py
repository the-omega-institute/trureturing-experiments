"""Uniform joint Fourier readout of the categorical round acute orbit law."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx, fmpz_mat

model = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, dot, det = (model[name] for name in ("apply", "dot", "det"))
start = model["probe"]
norm = dot(start, start)
modulus = 2*norm+1
count = 448
frequency_indices = np.array([
    [int.from_bytes(sha256(f"acute-so4-orbit:0:{j}:{k}".encode()).digest()[:4], "big")
     % modulus - norm for k in range(5)]
    for j in range(count)
], dtype=np.int64)
max_support = 0
uniform_subsets = set(combinations(range(5), 4))
ctx.prec = 120
scale = 2**23
factor_scale = 2**40
entries = [2*arb.pi()*j/modulus for j in range(modulus)]
values = ([x.cos() for x in entries], [x.sin() for x in entries])
quad = [[round(float(scale*f)) for f in basis] for basis in values]
for basis, quantized in zip(values, quad):
    assert all(abs(scale*x-y) < 1 for x,y in zip(basis,quantized))
cosines, sines = np.array(quad,dtype=np.int64)

for terminal in model["gates"]:
    endpoint = apply(terminal,start)
    support = defaultdict(set)
    for a,b,clock in model["acute_edges"](terminal):
        u,v = apply(a,start),apply(b,start)
        key = (*clock,dot(start,v),dot(u,endpoint))
        support[key].add(det((start,u,v,endpoint)))
    # The five ordered dot products already separate all finite oriented
    # orbit classes in this native model.
    assert all(len(values)==1 for values in support.values())
    n = len(support)
    max_support = max(max_support,n)
    assert n<=537
    uniform_subsets.intersection_update(
        mask for mask in tuple(uniform_subsets)
        if len({tuple(key[i] for i in mask) for key in support})==n)

    keys = np.array(sorted(support),dtype=np.int64)
    exponent = (frequency_indices @ keys.T)%modulus
    c,s = cosines[exponent],sines[exponent]
    assert 2*count*(scale+1)**2 < 2**63
    numerator = fmpz_mat((c.T@c+s.T@s).tolist())
    denominator = count*scale**2
    shift_times_scale = (factor_scale**2*121+2499)//2500
    shift_times_scale += factor_scale**2//2**16
    numeric = np.array(numerator.tolist(),dtype=float)/denominator
    factor = np.linalg.cholesky(numeric-(shift_times_scale/factor_scale**2)*np.eye(n))
    C = fmpz_mat(np.rint(factor_scale*factor).astype(np.int64).tolist())
    normalizer = factor_scale**2*denominator
    residual = factor_scale**2*numerator-denominator*(C*C.transpose())
    for i in range(n):
        residual[i,i] -= denominator*shift_times_scale
    assert max(sum(abs(residual[i,j]) for j in range(n)) for i in range(n))*2**18 < normalizer
    lower_gain = ((arb(11)/50)**2+arb(3)/2**18).sqrt()
    assert lower_gain-arb(2*n).sqrt()/scale > arb(11)/50

assert not uniform_subsets and max_support==537
G=arb(50)/50000
assert arb(11)/50-5*arb(max_support).sqrt()*G > arb(1)/10
assert 2*arb.pi()*norm**2/modulus < 973
print("The five dot products classify all native acute oriented orbits, and no four of them do uniformly.")
print("Largest orbit support: 537. The 448 joint frequencies have normalized gain >11/50.")
print("With width <=1/50000 and nearest ordinate within 50, normalized gain >1/10.")
