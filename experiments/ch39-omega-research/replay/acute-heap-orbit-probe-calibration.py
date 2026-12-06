"""Joint recovery from noisy Gram tuples at an imperfectly located probe."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, fmpq_mat


joint = run_path(str(Path(__file__).with_name("acute-heap-orbit-joint-noise.py")))
previous = joint["previous"]
catalogue = joint["catalogue"]
gates, dot, probe = (joint[name] for name in ("gates", "dot", "probe"))
compose, inverse, native = (joint[name] for name in ("compose", "inverse", "native"))
geometry = joint["geometry"]
spread = joint["spread"]
forms = [previous[name].ravel().tolist() for name in ("B","C")]
assert fmpq_mat(forms).rref()[1] == 2

gap = Fraction(19,10000)
scale = 10**9
nearby_cutoff = int(scale*gap)+2


def reference_labels(terminal_number):
    terminal = gates[terminal_number]
    routes, signatures = [], []
    for second in sorted({compose(inverse(gate),terminal) for gate in gates}):
        for first in gates:
            if compose(second,inverse(first)) not in native:
                continue
            x,u,v,r = geometry(probe,(first,second),terminal)
            overlaps = (dot(x,u),dot(u,v),dot(v,r),dot(x,v),dot(u,r))
            if any(overlap < -2*spread for overlap in overlaps[:3]):
                continue
            assert all(2*spread < overlap < 1-2*spread for overlap in overlaps[:3])
            rounded = [round(float(overlap.mid())*scale) for overlap in overlaps]
            assert all(abs(overlap-arb(value)/scale) < arb(1)/scale
                       for overlap,value in zip(overlaps,rounded))
            routes.append((first,second))
            signatures.append(rounded)
    data = np.array(signatures,dtype=np.int64)
    separation = np.maximum.reduce([np.abs(col[:,None]-col[None,:]) for col in data.T])
    close = np.triu(separation <= nearby_cutoff,1)
    for i,j in zip(*np.where(close)):
        differences = catalogue["overlap_forms"](*routes[i],terminal) - catalogue["overlap_forms"](*routes[j],terminal)
        # The only unresolved pairs are equal at the reference probe.
        assert fmpq_mat([*forms,*(matrix.ravel().tolist() for matrix in differences)]).rref()[1] == 2
    return len(routes)


counts = [reference_labels(terminal) for terminal in range(len(gates))]
assert len(counts) == 64 and max(counts) == 540
assert max(counts[terminal] for terminal in joint["orientation_splits"]) == 522
tuple_noise = arb(1)/1250
assert 2*(tuple_noise+2*spread) < arb(gap.numerator)/gap.denominator
print("Across all 64 terminals the acute catalogue is constant in the full probe ball.")
print("Distinct reference Gram labels are separated by >0.0019 in the maximum norm.")
print("Nearest-reference decoding is exact with probe error 0.00005 and tuple error 0.0008.")

references, centers, route_scale = (joint[name] for name in ("references","centers","route_scale"))
arithmetic_drift = 4*sum((reference*(1+route_scale*(center+13)))**2
                         for reference,center in zip(references,centers)).sqrt()
assert arithmetic_drift < 126
print(f"Euclidean unnormalized arithmetic drift is bounded by {arithmetic_drift.upper()} times the probe error.")
