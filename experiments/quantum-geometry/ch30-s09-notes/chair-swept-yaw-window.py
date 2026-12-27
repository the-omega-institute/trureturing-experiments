"""Check program for chair-swept-yaw-window.md (standard library only)."""
from fractions import Fraction as F
from itertools import product

from exact_tools import atan, check, finish, mul, sub

TAU, EPS, E = F(1, 512), F(1, 32), F(3, 512)
D_LOW, D_HIGH = F(31, 256), F(33, 256)


def trig(t):
    """cosine and sine of the angle with half-angle tangent t"""
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


C, S = trig(F(1, 1024))
K = 1 - C

# --- constants of the proof ---
check("tilt displacement: 12/1024^2 < (E - tau)^2", F(12, 1024 ** 2) < (E - TAU) ** 2)
check("|yaw| <= 1/16: 1 + 1/16 + E < 1 + 31/256", F(1, 16) + E < D_LOW)
check("S - 4k > 0 (the extent is concave in the axis direction)", S - 4 * K > 0)
c, s = trig(F(85, 1000))
check("a <= 1/6 < 2 arctan(0.085): cos a - sin a - E > 33/256",
      2 * atan(F(85, 1000))[0] > F(1, 6) and c - s - E > D_HIGH)
dd = D_HIGH + E
c, s = trig(F(3, 40))
check("a >= 3/20: cos a + sin a > 1 + 33/256 + E", 2 * atan(F(3, 40))[1] < F(3, 20) and c + s > 1 + dd)
check("a = pi/4: (1 + 2(33/256 + E))^2 < 2", (1 + 2 * dd) ** 2 < 2)
theta1, theta2 = mul(2, atan(F(144, 745))), mul(2, atan(F(65, 756)))
check("one-turn sweep: theta_1 - 2 eps > 3/10", theta1[0] - 2 * EPS > F(3, 10))


# --- the threshold a_* ---
U0, V0 = trig(F(1, 2360))       # u = |n_y| near 1, v = |n_x|


def extent(t):
    """Lower and upper bound of tau + F(a) for a = 2 arctan t."""
    c, s = trig(t)
    A, D = c + s, c - s
    value = TAU + A * (1 - K * U0 ** 2) + K * D * U0 * V0 + S * U0
    slope = 2 * K * A * V0 + K * D * U0 - (S + K * D * V0) * V0 / U0
    return value, value + slope ** 2 / (2 * (S - 2 * K * A))


wall = 1 + D_LOW
low, high = F(3, 50), F(7, 100)
assert extent(low)[1] < wall < extent(high)[0]
for _ in range(45):
    mid = (low + high) / 2
    a, b = extent(mid)
    if b < wall:
        low = mid
    elif a > wall:
        high = mid
    else:
        break
star = mul(2, (atan(low)[0], atan(high)[1]))
check("0.125365761 < a_* < 0.125365762", F("0.125365761") < star[0] and star[1] < F("0.125365762"))
width = sub(sub(mul(2, star), theta2), 2 * EPS)
check("length of the safe set of starting yaws: 0.01669570504 to 11 digits",
      all(abs(x - F("0.01669570504")) < F(1, 2 * 10 ** 11) for x in width))


# --- the example with d = 31/256 ---
def cross(a, b):
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def move(p, t, axis):
    """yaw with half-angle tangent t, maximal tilt about the axis, translation (1/512, 0, 0)"""
    c, s = trig(t)
    q = (c * p[0] - s * p[1], s * p[0] + c * p[1], p[2])
    dot = sum(x * y for x, y in zip(axis, q))
    r = cross(axis, q)
    return tuple(C * q[i] + S * r[i] + K * dot * axis[i] + (TAU if i == 0 else 0) for i in range(3))


def in_outer_chair(p, d):
    """interior of the withdrawn outer chair in the octant of the signs of p"""
    m = [abs(x) for x in p]
    return min(p) < 0 and all(d < x < 2 + d for x in m) and any(x > 1 + d for x in m)


yaw = F("0.0627651066")
cube = list(product((-1, 1), repeat=3))
for axis in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)):
    check(f"tilt about {axis}: all coordinates stay below 1 + 31/256",
          max(abs(x) for p in cube for x in move(p, yaw, axis)) < wall)
axis = (F(4720, 5569601), F(-5569599, 5569601), F(0))
check("the oblique axis is a unit vector", sum(x * x for x in axis) == 1)
e = F(1, 10 ** 11)
p = (1 - e, -1 + e, -1 + e)
check("oblique tilt: a point of the open central chair lands in the open lower outer chair (+,-,-)",
      in_outer_chair(move(p, yaw, axis), D_LOW) and [x > 0 for x in move(p, yaw, axis)] == [True, False, False])
print("      yaw 2 arctan(0.0627651066) - a_* =", float(2 * atan(yaw)[0] - star[1]))
finish()
