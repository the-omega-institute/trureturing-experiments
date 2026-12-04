"""Interval-certified optimal four-exposure schedules for specific duration laws."""
from flint import arb, arb_mat, arb_series, ctx
from math import comb, prod
from itertools import combinations

ctx.prec = 208
ctx.cap = 3
rates = [arb(p).log() / arb.pi() for p in (2, 3, 5, 7, 11, 13)]
R = prod(rates)

def second(x, z, duration):
    g = [x/(1+x+z), 1/(1+x+z), z/(1+x+z)]
    score = []
    for k in range(3):
        i, j = sorted({0, 1, 2} - {k})
        score.append(-1 / (16*g[i]*g[j]*(g[k]**2-g[i]**2)*(g[k]**2-g[j]**2)))
    if duration is None:
        # The leading coefficient of R^2 E(H^2|t) as t -> 0.
        e2 = sum(a*b for a, b in combinations(rates, 2))
        return 2*e2*sum(g[(k+1)%3]*g[(k+2)%3]*score[k]**2 for k in range(3))
    prob = [int(d == 0) for d in range(8)]
    for rate in rates:
        q = rate*duration
        prob = [(1-q)*prob[d] + q*sum(g[k]*prob[d^(1<<k)] for k in range(3))
                for d in range(8)]
    return sum(prob[7^(1<<k)]*score[k]**2 for k in range(3))

def differentiate(x, z, duration):
    jets = [second(arb_series([x, dx],3), arb_series([z, dz],3), duration)
            for dx, dz in ((1,0), (0,1), (1,1))]
    xx, zz, along = [2*s[2] for s in jets]
    cross = (along-xx-zz)/2
    return arb_mat([[s[1]] for s in jets[:2]]), arb_mat([[xx, cross], [cross, zz]])

def certify(duration):
    center = arb_mat([[arb('0.42')],[arb('2.35')]])
    for _ in range(9):
        gradient, jac = differentiate(*center, duration)
        center = arb_mat([[c.mid()] for c in center-jac.solve(gradient)])
    rad = arb('1e-30')
    box = [c+arb(0,rad) for c in center]
    grad,jac = differentiate(*center, duration)
    inv = jac.inv()
    C = arb_mat([[inv[i,j].mid() for j in range(2)] for i in range(2)])
    _,jbox = differentiate(*box, duration)
    bound = arb_mat([[1,0],[0,1]])-C*jbox
    assert all(sum(abs(bound[i, j]) for j in range(2)) < arb(1) / 4 for i in range(2))
    assert all(abs(v) < rad / 4 for v in C * grad)
    x,z = box
    assert 0 < x < 1 < z
    total = 1+x+z
    gaps = [x/total,1/total,z/total]
    correction = 0 if duration is None else duration**12
    optimum = second(x,z,duration)/R**2-correction
    binary = second(arb(1)/2,arb(2),duration)/R**2-correction
    print('duration', 'short, variance/t^2' if duration is None else duration.str(12),
          'gaps', [g.str(17) for g in gaps], 'optimum', optimum.str(17),
          'binary', binary.str(17), 'ratio', (optimum/binary).str(15))
    return gaps

gaps = [certify(d) for d in (None,arb(1)/2,arb(1),1/rates[-1])]
assert all(not a[0].overlaps(b[0]) for a,b in combinations(gaps,2))

# Test whether the endpoint law is least favorable at its own optimal schedule.
ctx.cap = 7
a,b,c = gaps[-1]
L = 1/rates[-1]
unit = arb_series([0,1],7)
support = second(a/b,c/b,L*unit)/R**2 - 2*L**12*unit**6
quotient = [sum(support[k] for k in range(j+1,7)) for j in range(6)]
bernstein = [sum(quotient[k]*comb(j,k)/comb(5,k) for k in range(j+1)) for j in range(6)]
print('quotient Bernstein coefficients', [v.str(15) for v in bernstein])
assert all(v > 0 for v in bernstein)
