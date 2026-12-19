"""Exact controls for a calibrated native bound on the folded Bell table."""
from fractions import Fraction as Q
from itertools import product
import json

C, D = Q(7, 25), Q(24, 25)
R = Q(72, 125)
SIGNS = (1, -1)
PAIRS = tuple(product(SIGNS, repeat=2))
AXES = ("X", "Y", "Z")
LABELS = ("I", *AXES)


def sign_table(a, b, g):
    return {(s, t): (1 + s*a + t*b + s*t*g) / 4 for s, t in PAIRS}


def verify_phase():
    e = Q(3, 5), -Q(4, 5)
    v = ((D, 0), (C*D, D**2))
    assert tuple(sum(x*y for x, y in zip(e, vb)) for vb in v) == (R, -R)
    assert C**2 + D**2 == 1 and sum(x*x for x in e) == 1
    rows = ((1/D, -C/D**2), (0, 1/D**2))
    row_lengths_squared = tuple(sum(x*x for x in row) for row in rows)
    assert row_lengths_squared == (1/D**4,) * 2
    assert tuple(sum((a+s*b)**2 for a, b in zip(*rows)) for s in SIGNS) == (
        Q(125, 96)**2, 1/R**2)
    assert tuple(sum(x*y for x, y in zip(row, e))*R for row in rows) == (
        Q(1, 2), -Q(1, 2))
    assert D**2/2 == Q(288, 625)
    grid = tuple(Q(i, 4) for i in range(-5, 6))
    checked = 0
    for a, b, g in product(grid, repeat=3):
        law = sign_table(a, b, g)
        feasible = min(law.values()) >= 0
        assert feasible == (abs(a) <= 1 and abs(b) <= 1
                            and abs(a+b)-1 <= g <= 1-abs(a-b))
        if feasible:
            atoms = {(s, t, u, v): law[s*u, t*v]/4
                     for (s, t), (u, v) in product(PAIRS, repeat=2)}
            assert all(sum(atoms[s,t,u,v] for u,v in PAIRS) == Q(1,4)
                       for s,t in PAIRS)
            assert all(sum(atoms[s,t,u,v] for s,t in PAIRS) == Q(1,4)
                       for u,v in PAIRS)
            assert all(sum(weight*value(s*u,t*v)
                           for (s,t,u,v),weight in atoms.items()) == moment
                       for value, moment in ((lambda x,y:x,a), (lambda x,y:y,b),
                                             (lambda x,y:x*y,g)))
            checked += 1

    equalities = {}
    for axis in (Q(9, 16), R):
        m = (axis/(2*R), -axis/(2*R))
        w = tuple(abs(x) + (1-sum(map(abs,m)))/2 for x in m)
        atoms = {(b,s,t,h,u,v): (w[b]*w[h]+s*t*u*v*m[b]*m[h])/16
                 for (b,h), (s,u), (t,v) in product(product(range(2), repeat=2),
                                                    PAIRS, PAIRS)}
        assert min(atoms.values()) >= 0 and sum(atoms.values()) == 1
        assert all(sum(value for (_,_,t,_,_,v),value in atoms.items()
                       if (t,v) == pair) == Q(1,4) for pair in PAIRS)
        assert sum((-1)**(b+h)*s*t*u*v*weight
                   for (b,s,t,h,u,v),weight in atoms.items()) == axis**2/R**2
        equalities[str(axis)] = {"zeros": sum(x == 0 for x in atoms.values()),
                                  "min_atom_at_unit_lifts": str(min(atoms.values()))}
    assert equalities[str(R)] == {"zeros": 32, "min_atom_at_unit_lifts": "0"}
    return {"fixed_disk": str(D**2/2), "adaptive_disk": str(R),
            "admissible_quarter_grid_tables": checked, "parity_laws": equalities}


def verify_extension():
    # Exact Pauli coefficients, with the leading I given index zero.
    coefficients = tuple(product(range(4), repeat=2))
    singlet = tuple(Q(int(a == b) * (1 if a == 0 else -1), 4)
                    for a,b in coefficients)
    left = (0, 1, 2, 3)

    def pure(axis, sign):
        return tuple(Q(int(i == 0) + sign*int(i == axis), 2) for i in left)

    def pair(axis, s, t):
        a, b = pure(axis, s), pure(axis, t)
        return tuple(a[i]*b[j] for i,j in coefficients)

    mixed = tuple(Q(int(i == j == 0), 4) for i,j in coefficients)
    anti = [tuple((a + b)/2 for a,b in zip(pair(i,1,-1), pair(i,-1,1)))
            for i in (1,2,3)]
    assert all(tuple(sum(entries)/4 for entries in zip(*(pair(i,s,t) for s,t in PAIRS)))
               == mixed for i in (1,2,3))
    assert tuple(sum(entries)-2*m for entries,m in zip(zip(*anti),mixed)) == singlet
    assert sum(Q(C**2*s*t,4) for s,t in PAIRS) == 0
    diagonal_bound, chsh_bound, singlet_weight_bound = 2*R**2, Q(28,5)*R**2, (1+6*R**2)/4
    assert diagonal_bound == Q(10368,15625) < Q(3,4)
    assert chsh_bound == Q(145152,78125) < 2
    assert singlet_weight_bound == Q(46729,62500) < Q(13,16)
    eta = Q(9,16)
    assert (Q(1,4)-eta**2/2, (1-4*eta**2)/16, (1-4*eta**2)/8) == (
        Q(47,512), -Q(17,1024), -Q(17,512))
    # The skew axis is (4 X + 3 Y)/5 in the calibrated frame.
    parity_c = tuple(tuple(-R**2*(int(i==j)-a*b) for j,b in enumerate((Q(4,5), Q(3,5), 0)))
                     for i,a in enumerate((Q(4,5), Q(3,5), 0)))
    parity_s = -(6*parity_c[0][0]+8*parity_c[1][1])/5
    assert parity_s == Q(943488,1953125)
    return {"diagonal_bound": str(diagonal_bound), "chsh_bound": str(chsh_bound),
            "singlet_weight_bound": str(singlet_weight_bound),
            "parity_boundary_chsh": str(parity_s),
            "eta_9_over_16_minima": ["47/512", "-17/1024", "-17/512"]}


def pauli_readout(joint, marginal):
    # Pauli actions and trace numerators use only Gaussian integers.
    indices = tuple(product(range(2), repeat=2))
    singlet = {(0,0): 0, (0,1): 1, (1,0): -1, (1,1): 0}

    def pauli(label, bit):
        return {"I": (bit, 1), "X": (1-bit, 1),
                "Y": (1-bit, (1-2*bit)*1j), "Z": (bit, 1-2*bit)}[label]

    def apply(left, right, vector):
        output = {}
        for a,b in indices:
            x,s = pauli(left,a)
            y,t = pauli(right,b)
            output[x,y] = s*t*vector[a,b]
        return output

    assert tuple(map(sum,joint)) == tuple(map(sum,zip(*joint))) == marginal
    assert min(x for row in joint for x in row) >= 0
    bell = tuple(apply("I", label, singlet) for label in LABELS)
    weights = [Q(0) for _ in LABELS]
    for i,j in product(range(4),repeat=2):
        output = apply(LABELS[i],LABELS[j],singlet)
        scores = [abs(sum(v[k].conjugate()*output[k] for k in indices))**2
                  for v in bell]
        assert sorted(scores) == [0,0,0,4]
        weights[scores.index(4)] += joint[i][j]

    def mean(left, right):
        value = Q(0)
        for vector, weight in zip(bell,weights):
            output = apply(left,right,vector)
            numerator = sum(vector[k].conjugate()*output[k] for k in indices)
            assert complex(numerator).imag == 0 and int(numerator.real) == numerator.real
            value += weight*Q(int(numerator.real),2)
        return value

    tensor = tuple(tuple(mean(a,b) for b in AXES) for a in AXES)
    assert all(mean("I",a) == mean(a,"I") == 0 for a in AXES)
    correlations = tuple(-(Q(3,5)*row[0]+sign*Q(4,5)*row[1])
                         for row,sign in product(tensor[:2],SIGNS))
    probabilities = [tuple((1+a*b*e)/4 for a,b in PAIRS) for e in correlations]
    assert all(sum(row) == 1 and row[0]+row[1] == row[0]+row[2] == Q(1,2)
               for row in probabilities)
    return weights, tensor, correlations, probabilities, sum(correlations)-2*correlations[3]


def verify_bell():
    marginal = (Q(83,150), Q(9,50), Q(9,50), Q(13,150))
    joint = [[Q(0) for _ in LABELS] for _ in LABELS]
    joint[0][0] = marginal[0]-Q(3,32)
    for i in range(1,4):
        joint[i][i] = marginal[i]-Q(1,32)
        joint[0][i] = joint[i][0] = Q(1,32)
    weight, tensor, e, table, score = pauli_readout(joint,marginal)
    assert weight == [Q(13,16),Q(1,16),Q(1,16),Q(1,16)]
    assert tensor == tuple(tuple(-Q(3,4)*int(i==j) for j in range(3)) for i in range(3))
    assert e == (Q(9,20),Q(9,20),Q(3,5),-Q(3,5)) and score == Q(21,10)
    assert max(map(max,table)) == Q(2,5)
    assert [sum(marginal[g]*(1 if g in (0,a) else -1) for g in range(4))
            for a in range(1,4)] == [Q(7,15), Q(7,15), C]
    assert Q(3,4)-Q(7,15)**2 == Q(479,900)
    assert Q(3,4)-C**2 == Q(1679,2500)
    assert Q(1,2)-C**2 == Q(527,1250)
    assert Q(14,5)*Q(7,15)**2 == Q(686,1125)
    assert score-Q(686,1125) == Q(3353,2250)
    endpoint = [[marginal[i]*int(i==j) for j in range(4)] for i in range(4)]
    max_weights, _, max_e, _, max_s = pauli_readout(endpoint,marginal)
    assert max_weights == [1,0,0,0] and max_s == Q(14,5)
    return {"bell_weights": list(map(str,weight)), "correlations": list(map(str,e)),
            "born_rows": [list(map(str,row)) for row in table], "chsh": str(score),
            "max_werner_bell_weights": list(map(str,max_weights)),
            "max_werner_correlations": list(map(str,max_e)), "max_werner_chsh": str(max_s)}


if __name__ == "__main__":
    assert __debug__
    print(json.dumps({"phase": verify_phase(), "extension": verify_extension(),
                      "logical_bell": verify_bell()}, indent=2))
