"""Two critical-line ordinates recover orientation at the first failure probe."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpq_mat

failure = run_path(str(Path(__file__).with_name("acute-heap-orbit-first-failure.py")))
model = failure["model"]
apply, det = model["apply"], model["det"]
ctx.prec = 128

# Lambda = 6t has minimal polynomial Lambda^2 - 465 Lambda + 6.
# Represent q before normalization by 6p + Lambda Bp.
lam = arb(48) / (1860 + arb(1860**2 - 384).sqrt())


class FieldElement(tuple):
    def __new__(cls, constant, linear):
        return tuple.__new__(cls, (constant, linear))

    def __add__(self, other):
        return FieldElement(self[0] + other[0], self[1] + other[1])

    def __neg__(self):
        return FieldElement(-self[0], -self[1])

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        a, b = self
        c, d = other
        return FieldElement(a*c - 6*b*d, a*d + b*c + 465*b*d)

    def __rmul__(self, n):
        return FieldElement(n*self[0], n*self[1])

    def __radd__(self, n):
        return FieldElement(n + self[0], self[1])

    def ball(self):
        return self[0] + self[1]*lam


constant = tuple(6*x for x in failure["p"])
linear = tuple(map(int, failure["direction"]))
start = tuple(map(FieldElement, constant, linear))


def overlap(u, v):
    return sum(a*b for a, b in zip(u, v))


@lru_cache(None)
def image(gate):
    return tuple(map(FieldElement, apply(gate, constant), apply(gate, linear)))


norm_squared = overlap(start, start)
labels = {k*norm_squared: k for k in (-2, -1, 1, 2)}
signed_terminals = {}

for terminal_no, terminal in enumerate(model["gates"]):
    end = image(terminal)
    fibres = defaultdict(list)
    # Acuteness is unchanged throughout the certified ball around the original probe.
    for first, second, _ in model["acute_edges"](terminal):
        u, v = image(first), image(second)
        gram = (overlap(start, u), overlap(u, v), overlap(v, end),
                overlap(start, v), overlap(u, end))
        fibres[gram].append((u, v))

    volumes = {}
    signed_routes = {}
    same_orientation_contrasts = []
    for gram, routes in fibres.items():
        if len(routes) == 1:
            continue
        by_sign = defaultdict(list)
        for u, v in routes:
            volume = det((start, u, v, end))
            if volume == (0, 0):
                by_sign[0].append((volume, (u, v)))
            else:
                enclosing = volume.ball()
                assert enclosing < 0 or enclosing > 0
                by_sign[1 if enclosing > 0 else -1].append((volume, (u, v)))
        if len(by_sign) == 1:
            same_orientation_contrasts.extend((route, routes[0]) for route in routes[1:])
            continue
        assert len(routes) == 2 and set(by_sign) == {-1, 1}
        (positive, positive_route), = by_sign[1]
        (negative, negative_route), = by_sign[-1]
        assert positive == -negative
        node = labels[2*(gram[3] - gram[4])]
        assert node not in volumes
        volumes[node] = positive
        signed_routes[node] = positive_route, negative_route

    if volumes:
        assert set(volumes) == {-2, -1, 1, 2}
        common_volume, = set(volumes.values())
        normalized = common_volume.ball()/norm_squared.ball()**2
        assert normalized > arb(129)/1000
        signed_terminals[terminal_no] = normalized
        print(f"Terminal {terminal_no} has nodes -1, -1/2, 1/2, 1 and |det|={normalized}")

        routes = [signed_routes[node] for node in (-2, -1, 1, 2)]
        for slot in (0, 1):
            all_contrasts = same_orientation_contrasts + routes
            states = sorted({route[slot] for pair in all_contrasts for route in pair})
            currents = [[int(a[slot] == state) - int(b[slot] == state) for state in states]
                        for a, b in all_contrasts]
            nuisance = currents[:-4]
            free_start = 2*(1-slot)
            nuisance_rank = fmpq_mat(nuisance).rref()[1]
            assert fmpq_mat(nuisance+currents[-4:][free_start:free_start+2]).rref()[1] == nuisance_rank
            assert fmpq_mat(currents).rref()[1] == nuisance_rank+2

assert set(signed_terminals) == {3, 19, 44, 60}

# Four bounded real readouts attain the optimal unscaled gain 2|det|.
weights = fmpq_mat([[1, 1, 1, 1], [-1, -1, 1, 1],
                    [1, -1, -1, 1], [-1, 1, -1, 1]])
assert weights*weights.transpose() == 4*fmpq_mat(
    [[int(i == j) for j in range(4)] for i in range(4)])


def hardy_z(height):
    theta = acb(arb(1)/4, height/2).lgamma().imag - height*arb.pi().log()/2
    return (acb(0, theta).exp()*acb(arb(1)/2, height).zeta()).real


width = arb(1)/50000
brackets = [(arb(209439)/2, arb(104720)), (arb(418879)/2, arb(209440))]
angles = [2*arb.pi()/3, 4*arb.pi()/3]
for index, ((lo, hi), angle) in enumerate(zip(brackets, angles), 1):
    assert hardy_z(lo) > 0 and hardy_z(hi) < 0
    assert abs(lo*width-angle) < width and abs(hi*width-angle) < width
    print(f"Critical-line ordinate {index} in ({lo}, {hi})")

# At the ideal angles the even and odd parts have gains 1 and sqrt(3).
# Sum of squared node coordinates is 5/2, giving the two-angle error bound.
gap_replay = width
gap_rh = 50*width
minimum_volume = arb(129)/1000
assert minimum_volume*(1-arb(5).sqrt()*gap_replay) > arb(16)/125
assert minimum_volume*(1-arb(5).sqrt()*gap_rh) > arb(16)/125
print("Two complex critical-line observations have real least gain >16/125.")
assert minimum_volume*(1/arb(2).sqrt()-arb(5).sqrt()*gap_rh/2) > arb(9)/100
print("With either exact prefix marginal, one of the two readings has gain >9/100.")

cutoff = arb(1317)/250000
rho = failure["spectral_chord"]
spread = ((cutoff**2-rho**2)/((1-lam/arb(6).sqrt())*(1-rho**2/2))).sqrt()
spread_bound = arb(1)/22000
assert spread < spread_bound
frequency_norm = sum((angle+gap_rh)**2 for angle in angles).sqrt()
cap_gain = (minimum_volume-4*spread_bound)*(
    1-arb(5).sqrt()*gap_rh-8*spread_bound*frequency_norm)
assert cap_gain > arb(16)/125
print("The same two spectral readings have gain >16/125 throughout the certified quadric cap.")
