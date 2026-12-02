"""Fourth CKM window for the single-count native shell readout under independent output flips."""
from flint import arb, ctx

ctx.prec = 224
contrast = 816 / arb(667443).sqrt()
coefficients = [2867901074317854, 2244783646095983, -26159596628302, 317020778282,
                -3841079775, 46535584, -563748, 6828]
grid = 2048
assert grid > 1679 + 10 + len(coefficients) - 1
nodes = []
for j in range(grid // 2 + 1):
    phase = 2 * arb.pi() * j / grid
    observable = sum(value * (k * phase).cos() for k, value in enumerate(coefficients)) / 10**17
    nodes.append((contrast * phase.cos(), observable, 1 if j in (0, grid // 2) else 2))

def strange_rms(loss):
    shift = arb('.22501')**2
    total = arb(0)
    centered = arb(0)
    for c, observable, multiplicity in nodes:
        p = (1 + (1 - loss) * c) / 2
        weight = multiplicity * p**1679 * (1-p)**10
        total += weight
        centered += weight * (observable - shift)
    return (shift + centered/total + arb(0, '7.1e-15')).sqrt()

baseline = strange_rms(arb(0))
print('zero-error fourth RMS', baseline.str(18), flush=True)
print('certified bounds', baseline.lower().str(20), baseline.upper().str(20), flush=True)
assert arb('.22500') < baseline < arb('.22502')
hull = baseline
for i in range(64):
    loss = arb(2*i+1,1) * arb('1e-6') / 128
    enclosure = strange_rms(loss)
    assert arb('.22500') < enclosure < arb('.22502')
    hull = hull.union(enclosure)
print('64 closed loss intervals through 1e-6, fourth RMS', hull.lower().str(16), hull.upper().str(16))
