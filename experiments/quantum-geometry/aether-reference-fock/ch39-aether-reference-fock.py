from fractions import Fraction as Q


def scalar_blocks(y, rod, clock):
    # y = M_P² k² / eta. Divide the returned kinetic and potential blocks
    # by M_P² and eta. Resolve inverse powers of k before taking the limit.
    kinetic = (
        (Q(12) - 16*y/(1+2*y), -4/(1+2*y), Q(0)),
        (-4/(1+2*y), 2/(1+2*y), Q(0)),
        (Q(0), Q(0), 1/(1+y)),
    )
    potential = (
        (3*rod - 2*y + 4*y**2/(1+y), -rod, Q(0)),
        (-rod, rod, Q(0)),
        (Q(0), Q(0), clock),
    )
    return kinetic, potential


kinetic, potential = scalar_blocks(Q(0), Q(1, 2), Q(1, 8))
assert kinetic == ((12, -4, 0), (-4, 2, 0), (0, 0, 1))
assert potential == ((Q(3, 2), Q(-1, 2), 0), (Q(-1, 2), Q(1, 2), 0), (0, 0, Q(1, 8)))
a = Q(1, 2)
for mode in (a, a/4, Q(0), Q(2, 5)):
    a00 = potential[0][0] - mode * kinetic[0][0]
    a01 = potential[0][1] - mode * kinetic[0][1]
    a11 = potential[1][1] - mode * kinetic[1][1]
    assert a00 * a11 - a01**2 == 2 * (a - mode) * (a - 4*mode)

scale = Q(18, 25)
assert tuple(scale * gap for gap in (a, a/4, Q(1, 8))) == (Q(9, 25), Q(9, 100), Q(9, 100))
assert tuple(scale * gap for gap in (a, Q(1, 8))) == (Q(9, 25), Q(9, 100))
print("Squared longitudinal gaps: 9/25, 9/100, 9/100; transverse pairs: 9/25, 9/100.")
