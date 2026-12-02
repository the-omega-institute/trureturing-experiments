"""Half-period variation of det(m I + L_q) on the nineteen-site clock torus."""
from itertools import combinations, product
from flint import acb, acb_mat, arb, ctx
from shell_frame_symmetry import N, R, d, link, softened

ctx.prec = 224
order = 7
roots = [acb(0, 2 * arb.pi() * j / order).exp() for j in range(order)]
points = list(product(range(order), repeat=2))
frequencies = list(product(range(-3, 4), repeat=2))
edges = [(i,j,d(i,j),link(i,j)) for i,j in combinations(range(N),2) if d(i,j) <= 804]
assert N == 19 and len(edges) == 135
assert {(i,j) for i,j,D,_ in edges if D in (724,804)} == {
    (i,j) for i in range(6) for j in range(6,9) if d(i,j) in (724,804)}
assert sum(softened(i,j) for i,j,_,_ in edges)==3

def unsoftened_coefficients(charge):
    # Characteristic polynomial of -L is det(m I + L).
    fixed = acb_mat(N,N)
    clocked = []
    for i,j,D,(a,b) in edges:
        z = acb(a, b * arb(R).sqrt())
        gain = (z / abs(z)) ** charge
        fixed[i,i] -= 1
        fixed[j,j] -= 1
        if D in (724,804):
            clocked.append((i,j,D,gain))
        else:
            fixed[i,j], fixed[j,i] = gain, gain.conjugate()
    values = []
    for s,t in points:
        matrix = acb_mat(fixed)
        for i,j,D,gain in clocked:
            z = gain * roots[s if D==724 else t]
            matrix[i,j], matrix[j,i] = z, z.conjugate()
        poly = matrix.charpoly().coeffs()
        assert len(poly)==20 and all(z.imag.contains(0) for z in poly)
        values.append([z.real for z in poly])
    return { (a,b): [sum(roots[(-a*s-b*t) % order] * row[k] for (s,t),row
                         in zip(points,values,strict=True)) / order**2 for k in range(N+1)]
            for a,b in frequencies }

limits = {1: (arb('.23766'),arb('1.624')), -3: (arb('.22154'),arb('1.570'))}
for q,(tau,ratio) in limits.items():
    fourier = unsoftened_coefficients(q)
    for k in range(N+1):
        constant = fourier[0,0][k].real
        odd = sum(abs(fourier[a,b][k]) for a,b in frequencies if a % 2)
        even = sum(abs(fourier[a,b][k]) for a,b in frequencies if not a % 2 and (a,b)!=(0,0))
        assert constant-even>0 and odd < tau*(constant-even)
    assert (1+tau)/(1-tau)/(1-arb('1e-8'))**19 < ratio
    print(q,'paired ratios below',ratio.str(8),'for all mass powers 0..19')
r = limits[1][1]**6 * limits[-3][1]**2
cosine = (r-1)/(r+1)
probability = (91523392902452-91143526741350*cosine-6115759418-223792)/10**17-arb('1.14e-16')
assert r < 46 and cosine < arb('.957') and probability.sqrt() > arb('.0065')
print('six unit-charge and two charge-minus-three factors',r.str(10),cosine.str(10),probability.sqrt().str(10))
