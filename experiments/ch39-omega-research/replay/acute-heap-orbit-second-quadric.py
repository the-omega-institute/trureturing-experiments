"""Verify the second quadric and transport the two-ordinate readout across its cap."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, ctx

earlier = run_path(str(Path(__file__).with_name("acute-heap-orbit-next-failure.py")))
unresolved, first_form, isolated_system = (
    earlier[key] for key in ("unresolved", "first_form", "isolated_system")
)
p, N, gates, dot, det, mul, bar, overlap_forms = (
    earlier[key] for key in ("p", "N", "gates", "dot", "det", "mul", "bar", "overlap_forms")
)

cutoff = Fraction(3, 125)
D = np.array([[0, 1, 1, 2], [1, -2, 0, 1], [1, 0, 2, -1], [2, 1, -1, 0]])
second_form = tuple(map(int, D.ravel()))
assert (D@D == 6*np.eye(4, dtype=np.int64)).all()
direction = -D@p
assert int(p@D@p) == 36


def row_bound(matrix):
    return int(np.abs(matrix).sum(axis=1).max())


def excludes_on_probe_ball(system):
    matrices = np.array(system).reshape(-1, 4, 4)
    for weights in product(range(-4, 5), repeat=len(system)):
        if next((weight for weight in weights if weight), 0) <= 0:
            continue
        matrix = np.tensordot(weights, matrices, axes=1)
        mp = matrix@p
        if earlier["excludes_zero"](int(p@mp), 32*mp, cutoff, row_bound(matrix)):
            return True
    return False


groups = unresolved(cutoff)
assert len(groups) == 25 and sum(map(len, groups.values())) == 150
other_systems = [
    system for system in groups
    if first_form not in system and second_form not in system and system != isolated_system
]
assert len(other_systems) == 11 and all(map(excludes_on_probe_ball, other_systems))
# The larger ball still lies in the chart interval used by the Sturm certificate.
R = arb(cutoff.numerator)/cutoff.denominator
p3, p4 = 4/arb(N).sqrt(), 17/arb(N).sqrt()
assert p4-R > 0 and (p3-R)/(p4+R) > arb(1)/5
assert (p3+R)/(p4-R) < arb(27)/100
earlier["verify_isolated_point"](groups[isolated_system])

ctx.prec = 144
t = 36/(6*N+arb((6*N)**2-6*36**2).sqrt())
point = tuple(a+int(b)*t for a,b in zip(p, direction))
norm = dot(point, point)
center = tuple(a/norm.sqrt() for a in point)
distance = (2-2*dot(p,center)/arb(N).sqrt()).sqrt()
assert arb("0.02371307284486792328") < distance < arb("0.02371307284486792329")
# Use I+tD as the positive form in the nearest-point identity.
spread = ((R**2-distance**2)/((1-t*arb(6).sqrt())*(1-distance**2/2))).sqrt()
epsilon = arb(3)/800
assert spread < epsilon


def excludes_on_cap(entries):
    matrix = np.array(entries).reshape(4, 4)
    image = tuple(dot(tuple(map(int,row)), center) for row in matrix)
    value = dot(center, image)
    gradient = 2*sum((a-value*b)**2 for a,b in zip(image,center)).sqrt()
    return abs(value) > epsilon*gradient+epsilon**2*(row_bound(matrix)+abs(value))


assert excludes_on_cap(first_form)
for system in groups:
    if second_form in system and len(system) > 1:
        assert any(excludes_on_cap(form) for form in system if form != second_form)


def weight_label(route, terminal_number, quadric):
    forms = overlap_forms(*route,gates[terminal_number])
    scale = 32*np.eye(4, dtype=np.int64)
    for k in (-2, -1, 1, 2):
        difference = 2*(forms[3]-forms[4])-k*scale
        if not difference.any() or earlier["primitive_form"](difference) == quadric:
            return k
    raise AssertionError("The node label must hold on the entire quadric.")


labels = defaultdict(set)
acute_pairs = groups[(second_form,)]
assert len(acute_pairs) == 16
for terminal_number, first, second in acute_pairs:
    terminal = gates[terminal_number]
    paths = [
        (center, *(tuple(x/4 for x in mul(mul(a,center),bar(b)))
                   for a,b in (*route,terminal)))
        for route in (first, second)
    ]
    for route in paths:
        assert all(2*epsilon < dot(a,b) < 1-2*epsilon for a,b in zip(route,route[1:]))
    volumes = [det(route) for route in paths]
    assert volumes[0]*volumes[1] < 0 and min(map(abs,volumes)) > arb(247)/1000
    label = weight_label(first, terminal_number, second_form)
    assert label not in labels[terminal_number]
    labels[terminal_number].add(label)
assert dict(labels) == dict.fromkeys((1,9,54,62), {-2,-1,1,2})

first_labels = defaultdict(set)
assert len(groups[(first_form,)]) == 16
for terminal_number, first, _ in groups[(first_form,)]:
    first_labels[terminal_number].add(weight_label(first, terminal_number, first_form))
assert dict(first_labels) == dict.fromkeys((3,19,44,60), {-2,-1,1,2})

gap = arb(1)/1000
gain = (arb(247)/1000-4*epsilon)*(1-arb(5).sqrt()*gap)
assert gain > arb(23)/100
print(f"Nearest point on the second quadric is at distance {distance}.")
print("Exactly four binary Gram splits occur at each of terminals 1, 9, 54 and 62 throughout the cap.")
print("The four split labels are constant on their respective quadrics.")
print(f"Both earlier critical-line readings retain real least gain greater than 23/100 (bound {gain}).")
