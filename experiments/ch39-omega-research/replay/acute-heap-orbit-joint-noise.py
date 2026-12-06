"""Joint Gram and prime-reading stability on the first intersection patch."""

from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, arb_mat


previous = run_path(str(Path(__file__).with_name("acute-heap-orbit-quadric-intersection.py")))
catalogue = previous["catalogue"]
compose, inverse, native = (catalogue[name] for name in ("compose", "inverse", "native"))
centers, references, route_scale = (previous[name] for name in ("all_centers", "references", "route_scale"))
gates, dot, det, probe = (previous[name] for name in ("gates", "dot", "det", "x"))
geometry, arithmetic = (previous[name] for name in ("geometric_path", "prime_reading"))
orientation_splits = previous["node_and_volume"]
spread = previous["patch_spread"]
row_perturbation = previous["row_perturbation"]


def identity(n):
    return arb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def real_vector(readings):
    return [component for reading in readings for component in (reading.real, reading.imag)]


def route_vectors(terminal_number):
    """Cover every acute route on the patch using the overlap Lipschitz bound."""
    terminal = gates[terminal_number]
    weights = []
    strict = []
    for middle in sorted({compose(inverse(gate),terminal) for gate in gates}):
        for first in gates:
            if compose(middle,inverse(first)) not in native:
                continue
            path = geometry(probe,(first,middle),terminal)
            if any(dot(a,b) < -2*spread for a,b in zip(path,path[1:])):
                continue
            x,u,v,r = path
            overlaps = (dot(x,u),dot(u,v),dot(v,r),dot(x,v),dot(u,r))
            volume = det(path)
            weights.append((overlaps[3]-overlaps[4],volume))
            if all(0 < entry < 1 for entry in overlaps[:3]):
                strict.append((overlaps,volume))
    assert len(weights) <= 1224
    return weights,strict


def gram_majorant(weights, displacement):
    """Majorize the arithmetic Gram contribution of all one-signed classes."""
    columns = []
    error_squared = arb(0)
    for weight,volume in weights:
        # Approximate each centered read with its calibrated carrier.
        readings = [volume*reference*acb(0,center*route_scale*weight).exp()
                    for center,reference in zip(centers,references)]
        columns.append([value.mid() for value in real_vector(readings)])
        assert all(abs(value-rounded) < arb("1e-12")
                   for value,rounded in zip(real_vector(readings),columns[-1]))
        for center,reference in zip(centers,references):
            # The first absolute spectral moment about the center is <13.
            # Across the patch the determinant and the Gram weight each
            # change by at most four times the probe displacement.
            error = (reference*(4*displacement + abs(volume)*route_scale*(26+4*displacement*center))
                     + arb("2e-12"))
            error_squared += error**2
    matrix = arb_mat(columns).transpose()
    # Apply (V+E)(V+E)^T <= (1+u)VV^T+(1+1/u)||E||_F^2 I.
    u = arb(1)/100
    return (1+u)*matrix*matrix.transpose()+(1+1/u)*error_squared*identity(6)


def verify_gain(split_matrix, majorant, split_displacement, gain, weight):
    d = arb(weight)**2-gain**2
    assert d > 0
    conditioned = identity(6)+majorant/d
    # W^{-1/2} contracts, since W=I+U/d with U positive semidefinite.
    # Thus the same Frobenius error bound applies to the conditioned splitter.
    gram = split_matrix.transpose()*conditioned.inv()*split_matrix
    inverse_gram = gram.inv()
    size = split_matrix.ncols()
    for k in range(1,size+1):
        assert arb_mat([[gram[i,j] for j in range(k)] for i in range(k)]).det() > 0
    center_gain = 1/sum(inverse_gram[j,j] for j in range(size)).sqrt()
    uniform_gain = arb(2).sqrt()*(center_gain-split_displacement)
    assert uniform_gain > gain
    return uniform_gain


def amplification_witness(strict, split_terms, split_matrix):
    # A subset of pairwise distinct single-orientation classes is enough
    # to exhibit a nearly invisible change of a genuine probability law.
    selected, columns = [], []
    for overlaps,volume in strict:
        weight = overlaps[3]-overlaps[4]
        if any(weight.overlaps(split_weight) for split_weight,_ in split_terms):
            continue
        if any(all(a.overlaps(b) for a,b in zip(overlaps,previous_label))
               for previous_label in selected):
            continue
        selected.append(overlaps)
        columns.append(real_vector([volume*arithmetic(center,route_scale*weight)
                                    for center in centers]))
    left = arb_mat(columns).transpose()
    n,k = left.ncols(),split_matrix.ncols()
    L,M = (np.array([[float(value.mid()) for value in row] for row in matrix.tolist()])
           for matrix in (left,split_matrix))
    # The candidate cancels arithmetic rows and uses a common adjustment
    # of the split totals to keep the total probability mass fixed.
    Qinverse = np.eye(n)-np.ones((n,n))/(n+k)
    W = np.linalg.inv(np.eye(6)+L@Qinverse@L.T)
    _,directions = np.linalg.eigh(M.T@W@M)
    diffs = directions[:,0]
    totals = -Qinverse@L.T@W@(2*M@diffs)
    v = [round(10**9*entry) for entry in diffs]
    u = [round(10**9*entry) for entry in totals]
    split_sum = -arb(sum(u))/k
    arith = left*arb_mat([[a] for a in u])+2*split_matrix*arb_mat([[b] for b in v])
    gram_error = sum(a*a for a in u)+k*split_sum**2
    mass_change = sum(a*a for a in u)+2*sum(b*b for b in v)+k*split_sum**2/2
    observed_change = gram_error+sum(arith[i,0]**2 for i in range(6))
    ratio = (observed_change/mass_change).sqrt()
    assert ratio < arb(1)/112
    print(f"Terminal 3: a zero-total mass direction has unit-weight gain {ratio}.")


for terminal_number,splits in sorted(orientation_splits.items()):
    weights,strict = route_vectors(terminal_number)
    matrix = arb_mat([real_vector([volume*arithmetic(center,route_scale*w)
                                  for center in centers])
                      for w,volume in splits]).transpose()
    displacement = (len(splits)*sum(bound**2 for bound in row_perturbation)).sqrt()
    local = gram_majorant(weights,arb(0))
    uniform = gram_majorant(weights,spread)
    at_center = verify_gain(matrix,local,arb(0),arb(43)/5000,1)
    on_patch = verify_gain(matrix,uniform,displacement,arb(7)/200,32)
    print(f"Terminal {terminal_number}, {len(weights)} route columns, joint gains "
          f"{at_center.lower()} at unit Gram weight and {on_patch.lower()} across the patch at weight 32")
    if terminal_number == 3:
        amplification_witness(strict,splits,matrix)
print("Joint gains >0.0086 at the intersection (Gram weight 1) and >0.035 on its patch (Gram weight 32).")
