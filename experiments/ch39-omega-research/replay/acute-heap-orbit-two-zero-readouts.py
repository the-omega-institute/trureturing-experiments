"""Two even phase reads separate the round orbit and marginal cycle space."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx, fmpz_mat

model = run_path(str(Path(__file__).with_name("acute-heap-orbit-recovery.py")))
apply, det, dot, mul = (model[name] for name in ("apply", "det", "dot", "mul"))
start = model["probe"]
norm = dot(start, start)
axis = (0, 1, 0, 0)
ctx.prec = 128
frequencies = (arb(248)/5, arb(356)/5)
denominator = 2**26
factor_scale = 2**40
cosines = [[(arb(n)*f/norm).cos() for n in range(norm+1)] for f in frequencies]
rounded = [[round(float(x*denominator)) for x in row] for row in cosines]
assert all(abs(denominator*x-a) < 1 for row, integers in zip(cosines, rounded)
           for x, a in zip(row, integers))

for terminal in model["gates"]:
    endpoint = apply(terminal, start)
    groups = defaultdict(list)
    orbit_classes = defaultdict(list)
    contacts = []
    for k, (first, second, clock) in enumerate(model["acute_edges"](terminal)):
        u, v = apply(first, start), apply(second, start)
        orbit = (clock, dot(start, v), dot(u, endpoint), det((start, u, v, endpoint)))
        for key in ((0, u), (1, v), (2, orbit)):
            groups[key].append(k)
        orbit_classes[orbit].append(k)
        contacts.append(abs(dot(mul(u, axis), v)))
    pairs = [pair for pair in orbit_classes.values() if len(pair) > 1]
    if pairs:
        selected = [j for pair in pairs for j in pair]
        rows = [[int(j in group) for j in selected] for group in groups.values()]
        basis = model["primitive_kernel_basis"](rows, len(selected))
        assert len(basis) in (1,2)
        assert all(len(column)==6 and sum(c*c for c in column.values())==6 for column in basis)
        if len(basis)==2:
            assert not (set(basis[0]) & set(basis[1]))
        phase = [[sum(c*cosine[contacts[selected[j]]] for j,c in column.items())
                  for column in basis] for cosine in cosines]
        a = sum(row[0]**2 for row in phase)-6*(arb(3)/4)**2
        assert a > 0
        if len(basis) == 2:
            b = sum(row[0]*row[1] for row in phase)
            d = sum(row[1]**2 for row in phase)-6*(arb(3)/4)**2
            assert a*d-b*b > 0

    n = len(contacts)
    assert n<=540
    incidence = np.zeros((len(groups), n), dtype=np.int64)
    for row, columns in enumerate(groups.values()):
        incidence[row,columns] = 1
    base_gram = fmpz_mat((incidence.T @ incidence).tolist())
    phase_integer = fmpz_mat([[cosine[j] for j in contacts] for cosine in rounded])
    phase_gram = phase_integer.transpose()*phase_integer
    for weight, numerator, divisor in ((1,1,20), (16,11,20)):
        # Exact Gram for the rounded phase matrix and a tentative factor.
        integer_gram = (weight*denominator)**2*base_gram+phase_gram
        shift = (numerator/divisor)**2+2**-19
        proposal = np.array(integer_gram.tolist(), dtype=float)/denominator**2
        factor = np.linalg.cholesky(proposal-shift*np.eye(n))
        integer_factor = fmpz_mat(np.rint(factor_scale*factor).astype(np.int64).tolist())
        scale_squared = factor_scale**2*denominator**2
        shift_scaled = (factor_scale**2*numerator**2+divisor**2-1)//divisor**2
        shift_scaled += factor_scale**2//2**19
        residual = factor_scale**2*integer_gram-denominator**2*(integer_factor*integer_factor.transpose())
        for row in range(n):
            residual[row,row] -= denominator**2*shift_scaled
        assert max(sum(abs(residual[row,j]) for j in range(n)) for row in range(n))*2**21 < scale_squared
        noise = arb(2*n).sqrt()/denominator
        assert (arb(numerator)/divisor+noise)**2 < arb(numerator)**2/divisor**2+arb(3)/2**21

G = arb(50)/50000
assert arb(1)/20-arb(1080).sqrt()*G > arb(1)/59
assert arb(11)/20-arb(1080).sqrt()*G > arb(1)/2
assert arb(3)/4-arb(24).sqrt()*G > arb(37)/50
assert arb(1)/20-arb(1080).sqrt()*G/2 > arb(1)/30
assert arb(11)/20-arb(1080).sqrt()*G/2 > arb(8)/15
print("Frequencies 248/5 and 356/5 have ideal gain >3/4 on all cycle kernels.")
print("The complete ideal maps have gains >1/20 at unit weight and >11/20 at categorical weight 16.")
print("At width 1/50000 and nearest ordinate within 50, the gains exceed 1/59 and 1/2, and the kernel gain exceeds 37/50.")
print("At half that width the full gains exceed 1/30 and 8/15.")
