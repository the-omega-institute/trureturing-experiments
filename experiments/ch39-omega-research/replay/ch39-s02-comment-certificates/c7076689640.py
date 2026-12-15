from flint import arb as R, arb_series as A, ctx
ctx.prec = 256

def xi(h):
    z = A([R(1)/2+h, 1], 3)
    return z*(z-1)/2 * (-z*R.pi().log()/2).exp() * (z/2).gamma() * z.zeta()

v = xi(0)
chi = 2*v[2]/v[0]
weights = [8544921875, -16976003576, 14684762428, -8445320648, 2194079281]
tvals, lvals = [], []
for h in (0, 4, 8, 12, 16):
    v = xi(h)
    m = v[1]/v[0]
    tvals.append(m/(h*chi) if h else R(1))
    lvals.append((2*v[2]/v[0]-m*m)/chi)

def contrast(vals):
    return sum(w*x for w,x in zip(weights,vals))/sum(map(abs,weights))

t, l = contrast(tvals), contrast(lvals)
assert R('0.00005682375418187632') < t < R('0.00005682375418187634')
assert R('-0.00002712547065199577') < l < R('-0.00002712547065199575')
assert R('0.67688241665513159') < t/(t-l) < R('0.67688241665513162')
