"""The nearest two-quadric intersection and its six-dimensional orientation splits."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, arb_mat, ctx, fmpq_mat


root = Path(__file__).parent
catalogue = run_path(str(root/"acute-heap-orbit-next-failure.py"))
arithmetic = run_path(str(root/"acute-heap-orbit-prime-window.py"))
unresolved, p, gates, B, det, dot, mul, bar = (
    catalogue[name] for name in ("unresolved", "p", "gates", "B", "det", "dot", "mul", "bar")
)
prime_reading, centers, route_scale = (
    arithmetic[name] for name in ("prime_reading", "centers", "route_scale")
)
ctx.prec = 144
C = np.array([[2,-1,0,1],[-1,0,-1,2],[0,-1,-2,-1],[1,2,-1,0]])
forms = [arb_mat(B.tolist()),arb_mat(C.tolist())]
start = arb_mat([[x] for x in p])
identity = arb_mat(np.eye(4,dtype=int).tolist())
midpoint = arb_mat([[arb("0.00542413643994707706844")],[arb("0.00688662544209493322488")]])
box_radius = arb("1e-20")
box = arb_mat([[arb(midpoint[i,0],box_radius)] for i in range(2)])


def constraint(parameters):
    a, b = parameters[0,0], parameters[1,0]
    metric = identity-a*forms[0]-b*forms[1]
    inverse = metric.inv()
    point = inverse*start
    images = [form*point for form in forms]
    residual = arb_mat([[(point.transpose()*image)[0,0]] for image in images])
    derivative = arb_mat([[2*(left.transpose()*inverse*right)[0,0] for right in images]
                          for left in images])
    return point,residual,derivative


_, value, nearby_derivative = constraint(midpoint)
# A fixed dyadic matrix preconditions the Newton map on the entire box.
candidate_inverse = nearby_derivative.inv()
preconditioner = arb_mat([[candidate_inverse[i,j].mid() for j in range(2)] for i in range(2)])
assert not preconditioner.det().contains(0)
point, _, derivative = constraint(box)
defect = arb_mat([[1,0],[0,1]])-preconditioner*derivative
correction = preconditioner*value
for i in range(2):
    contraction = sum(abs(defect[i,j]) for j in range(2))
    assert contraction < arb(1)/2
    assert abs(correction[i,0])+contraction*box_radius < box_radius
# Banach's theorem gives a common zero. The row-norm bound proves
# positive definiteness of I-aB-bC for all parameters in the box.
row_bounds = [int(np.abs(form).sum(axis=1).max()) for form in (B,C)]
metric_floor = 1-sum(bound*abs(box[i,0]) for i,bound in enumerate(row_bounds))
assert metric_floor > 0
q = tuple(point[i,0] for i in range(4))
norm = dot(q,q).sqrt()
x = tuple(t/norm for t in q)
distance = (2-2*dot(p,x)/arb(dot(p,p)).sqrt()).sqrt()
assert arb("0.01578873362817123") < distance < arb("0.01578873362817124")
print(f"Unique nearest point on the intersection has chordal distance {distance}.")
patch_radius = arb("0.0157888")
patch_spread = arb(1)/20000
assert ((patch_radius**2-distance**2)/(metric_floor*(1-distance**2/2))).sqrt() < patch_spread

radius = Fraction(2,125)
assert distance < arb(radius.numerator)/radius.denominator
candidate_systems = unresolved(radius)
assert len(candidate_systems) == 4 and sum(map(len,candidate_systems.values())) == 50
flat_forms = [B.ravel().tolist(),C.ravel().tolist()]
assert fmpq_mat(flat_forms).rref()[1] == 2
first_form, new_form = map(tuple,flat_forms)
other, = [system for system in candidate_systems if first_form not in system]
assert catalogue["combination_excludes"](other)
assert all(new_form in system for system in candidate_systems
           if system != other and system != (first_form,))


def geometric_path(probe,route,terminal):
    return (probe,*(tuple(t/4 for t in mul(mul(a,probe),bar(b)))
                    for a,b in (*route,terminal)))


# Up to the intersection, all possible splits are from the first quadric.
# The cap bound about its closest point extends the original volume estimates.
first_failure = catalogue["first_failure"]
r = arb(radius.numerator)/radius.denominator
rho = first_failure["spectral_chord"]
first_step = first_failure["step"]
first_spread = ((r**2-rho**2)/((1-first_step*arb(6).sqrt())*(1-rho**2/2))).sqrt()
assert first_spread < arb(61)/4000
registered = tuple(arb(a)/arb(dot(p,p)).sqrt() for a in p)
first_point = first_failure["closest"]
first_point = tuple(a/dot(first_point,first_point).sqrt() for a in first_point)
assert len(candidate_systems[(first_form,)]) == 16
labels = defaultdict(set)
unit_scale = 32*np.eye(4,dtype=np.int64)
for terminal_number,first,second in candidate_systems[(first_form,)]:
    for route in (first,second):
        path = geometric_path(registered,route,gates[terminal_number])
        for a,b in zip(path,path[1:]):
            overlap = dot(a,b)
            assert overlap > 2*r
            # 1-overlap is 3/2 times the squared distance to the native
            # rotation's fixed plane. A chordal displacement r cannot
            # reach that plane if the squared distance exceeds r^2.
            assert 1-overlap > 3*r**2/2
    volumes = [det(geometric_path(first_point,route,gates[terminal_number]))
               for route in (first,second)]
    assert volumes[0]*volumes[1] < 0 and min(map(abs,volumes)) > arb(129)/1000
    overlaps = catalogue["overlap_forms"](*first,gates[terminal_number])
    difference = 2*(overlaps[3]-overlaps[4])
    for label in (-2,-1,1,2):
        shifted = difference-label*unit_scale
        if not shifted.any() or catalogue["primitive_form"](shifted) == first_form:
            labels[terminal_number].add(label)
assert dict(labels) == dict.fromkeys((3,19,44,60),{-2,-1,1,2})

phase_gain = 1-arb(8).sqrt()/4000
base_gain = (arb(129)/1000-4*arb(61)/4000)*phase_gain*(arb(71)/20)
assert base_gain > arb(6)/25
print("Before the intersection, both original arithmetic readings have gain >0.24 whenever orientation splits.")

node_and_volume = defaultdict(list)
for system,pairs in candidate_systems.items():
    excluded = False
    for entries in system:
        if fmpq_mat([*flat_forms,list(entries)]).rref()[1] != 2:
            matrix = np.array(entries).reshape(4,4)
            image = tuple(dot(row,x) for row in matrix.tolist())
            bound = int(np.abs(matrix).sum(axis=1).max())
            assert abs(dot(x,image)) > 2*patch_spread*bound
            excluded = True
            break
    if excluded:
        continue
    for terminal_number,first,second in pairs:
        paths = [geometric_path(x,route,gates[terminal_number]) for route in (first,second)]
        for path in paths:
            assert all(2*patch_spread < dot(a,b) < 1-2*patch_spread
                       for a,b in zip(path,path[1:]))
        volume,opposite_volume = map(det,paths)
        assert volume*opposite_volume < 0 and min(abs(volume),abs(opposite_volume)) > 4*patch_spread
        _,u,v,end = paths[0]
        weight = dot(x,v)-dot(u,end)
        assert all(abs(weight-other) > 8*patch_spread for other,_ in node_and_volume[terminal_number])
        node_and_volume[terminal_number].append((weight,abs(volume)))

six = (3,19,44,60)
two = (4,10,20,29,34,43,53,59)
assert {terminal:len(splits) for terminal,splits in node_and_volume.items()} == {
    **dict.fromkeys(six,6), **dict.fromkeys(two,2)
}
print("Four terminals have six binary Gram splits each. Eight others have two each.")

third = arb(730000)
all_centers = (*centers,third)
references = [prime_reading(center,arb(0)).real for center in all_centers]
assert arb("1.44428") < references[-1] < arb("1.44429")
mass = 2+arb.const_euler()-(4*arb.pi()).log()
assert all(mass*((center+12)**2+arb(1)/4)*12*arb(-72).exp() < reference
           for center,reference in zip(all_centers,references))
row_perturbation = [4*patch_spread*reference*(1+route_scale*(center+13))
                    for center,reference in zip(all_centers,references)]
for terminal,splits in node_and_volume.items():
    readings = [[volume*prime_reading(center,route_scale*weight)
                 for weight,volume in splits]
                for center in all_centers]
    matrix = arb_mat([part for row in readings for part in (
        [z.real for z in row],[z.imag for z in row])])
    gram = matrix.transpose()*matrix
    # The inverse trace bounds the reciprocal of the least squared gain.
    inverse = gram.inv()
    trace = sum(inverse[j,j] for j in range(len(splits)))
    # Sylvester's criterion proves that the interval Gram matrix preserves
    # positive definiteness even for very small singular values.
    for k in range(1,len(splits)+1):
        assert arb_mat([[gram[i,j] for j in range(k)] for i in range(k)]).det() > 0
    gain = 1/trace.sqrt()
    assert gain > arb(1)/25
    perturbation = (len(splits)*sum(error**2 for error in row_perturbation)).sqrt()
    assert gain-perturbation > arb(1)/40
    print(f"Terminal {terminal}: nearest-point gain exceeds {gain.lower()}.")
print("The same three prime-side readings retain gain >0.025 on the certified intersection patch.")
