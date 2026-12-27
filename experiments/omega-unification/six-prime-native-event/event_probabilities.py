"""Interval calculation of the actual native orthogonal-event probabilities."""
from itertools import combinations, product
from flint import acb, arb, ctx

ctx.prec = 128
zeros = [z.imag for z in acb.zeta_zeros(1,129)]
assert all(x < y for x,y in zip(zeros, zeros[1:]))
assert zeros[-2] < 284 < zeros[-1]
left, right = (2,3,5), (7,11,13)
a,b = (0,18,57), (14,43,13)
matrix=[]
for i, p in enumerate(left):
    row=[]
    for j,q in enumerate(right):
        freq = arb(p).log()-arb(q).log()
        phase = arb.pi()*(a[i]-b[j])/32
        row.append(sum((height*freq+phase).cos() for height in zeros[:128])/128)
    matrix.append(row)

prob={}
factor = 1/(18*arb.pi()**2)
for shift in range(3):
    for signs in product((-1,1),repeat=3):
        if signs[0]*signs[1]*signs[2] != 1:
            continue
        code = sum(signs[i]*matrix[i][(i+shift)%3] for i in range(3))
        prob[shift,signs] = arb(3)/8 - factor*code
distances = [(abs(prob[k]-prob[l]),k,l) for k,l in combinations(prob,2)]
best,k,l=min(distances,key=lambda t:float(t[0]))
assert all(best < gap for gap,j,h in distances if (j,h)!=(k,l))
print('closest pair',k,l,'gap',best,'first',prob[k],'second',prob[l])
