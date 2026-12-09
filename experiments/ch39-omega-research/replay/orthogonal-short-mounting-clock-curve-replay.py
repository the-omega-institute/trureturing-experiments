"""Certify the limiting branch and replay its physical gaps."""

from pathlib import Path
import runpy

from mpmath import iv, mp


iv.dps = 42


def curve(c, sqrt):
    mu = (sqrt(2) - 1) / 2
    delta = 1 / 2 - mu * mu

    def metric(s):
        return sqrt(mu * mu + delta * s * s)

    def metric_prime(s):
        return delta * s / metric(s)

    q = c * c + 2
    v = 1 / sqrt(1 + c * c)
    u = c * v
    f = 2 * u
    length = metric(u) + mu + c * metric(v)
    reference = mu * mu * q + delta * f * f
    discriminant = sqrt(2 * reference - length * length)
    a = (length - discriminant) / (2 * mu)
    b = sqrt(q - a * a)
    area = sqrt(1 + 2 * c * c)

    u_prime = v * v * v
    f_prime = 2 * u_prime
    length_prime = metric_prime(u) * u_prime + metric(v) - c * c * metric_prime(v) * u_prime
    reference_prime = 2 * mu * mu * c + 2 * delta * f * f_prime
    discriminant_prime = (reference_prime - length * length_prime) / discriminant
    a_prime = (length_prime - discriminant_prime) / (2 * mu)
    b_prime = (c - a * a_prime) / b
    gap_angle = a * b - area
    gap_total = a + b - (c + 2)
    angle_derivative = a_prime * b + a * b_prime - 2 * c / area
    total_derivative = a_prime + b_prime - 1
    return (a, b, f, length - mu * a, gap_angle, gap_total,
            angle_derivative, total_derivative)


for index in range(2200, 5000):
    c = iv.mpf([str(index), str(index + 1)]) / 1000
    a, b, f, branch, _, _, angle_prime, total_prime = curve(c, iv.sqrt)
    assert a > 0 and b > a and b > f and branch > 0
    assert angle_prime > 0 and total_prime > 0, (c, angle_prime, total_prime)

assert curve(iv.mpf("2.2"), iv.sqrt)[4] < 0
assert curve(iv.mpf("2.5"), iv.sqrt)[4] > 0
assert curve(iv.mpf("4"), iv.sqrt)[5] < 0
assert curve(iv.mpf("5"), iv.sqrt)[5] > 0

mp.dps = 45
angle_root = mp.findroot(lambda c: curve(c, mp.sqrt)[4], (mp.mpf("2.2"), mp.mpf("2.5")))
total_root = mp.findroot(lambda c: curve(c, mp.sqrt)[5], (mp.mpf("4"), mp.mpf("5")))
print("PASS. Feasible mounting and strictly increasing gaps on 2800 interval panels.")
print("Limiting equal-return-angle shape =", mp.nstr(angle_root, 17))
print("Limiting equal-total-normal-angle shape =", mp.nstr(total_root, 17))

geometry = runpy.run_path(str(Path(__file__).with_name("orthogonal-mounted-echo-replay.py")))
mounting = geometry["mounting"]
dot = geometry["dot"]
unit = geometry["unit"]
oriented_chord_signal = geometry["oriented_chord_signal"]


def mounted_at_scale(t, c):
    overlap = mp.cos(t)**2 * mp.cos(c*t)

    def pair_angles(first):
        second = mp.acos(overlap / mp.cos(first))
        return first, second

    initial = t * curve(c, mp.sqrt)[0]
    first = mp.findroot(
        lambda angle: mounting(t, c, pair_angles(angle))[0],
        (initial * mp.mpf("0.999"), initial * mp.mpf("1.001")),
    )
    a, b = pair_angles(first)
    residual, triple, pair, _ = mounting(t, c, (a, b))
    assert abs(residual) < mp.mpf("1e-44")
    assert abs(dot(pair[0], pair[1])*dot(pair[1], pair[2]) - overlap) < mp.mpf("1e-44")
    assert abs(dot(triple[0], triple[-1]) - overlap) < mp.mpf("1e-44")
    return (a, b), triple, pair


def closed_transport(vertices):
    total = mp.eye(4)
    for start, end in zip(vertices, vertices[1:] + vertices[:1]):
        term = end*start.T - start*end.T
        total = (mp.eye(4) + term + term*term/(1 + dot(start, end))) * total
    return total


def rotation_angle(rotation):
    return mp.acos((sum(rotation[i, i] for i in range(4)) - 2) / 2)


def scaled_clock_gaps(t, c):
    (a, b), triple, pair = mounted_at_scale(t, c)
    angle_gap = 2 * (rotation_angle(closed_transport(pair))
                     - rotation_angle(closed_transport(triple))) / t**2
    total_gap = (a + b - (2 + c)*t) / t
    return angle_gap, total_gap


for c in map(mp.mpf, ("2.2", "2.5", "4", "5")):
    t = mp.mpf("0.002")
    measured = scaled_clock_gaps(t, c)
    limits = curve(c, mp.sqrt)[4:6]
    assert all(abs(value-limit) < mp.mpf("0.001") for value, limit in zip(measured, limits))
    print(f"t={t} C={c} return-gap={mp.nstr(measured[0], 10)} "
          f"angle-sum-gap={mp.nstr(measured[1], 10)}")

clock = mp.mpf("0.00001")
repetitions = 1000
amplified_readings = []
for c in map(mp.mpf, ("2.2", "2.5", "4", "5")):
    initial = mp.sqrt(2 * clock / (c*c + 2))
    t = mp.findroot(lambda scale: -mp.log(mp.cos(scale)**2 * mp.cos(c*scale)) - clock,
                    (initial * mp.mpf("0.999"), initial * mp.mpf("1.001")))
    _, triple, pair = mounted_at_scale(t, c)
    midpoint = unit(pair[0] + pair[-1])
    mirror = 2 * midpoint * midpoint.T - mp.eye(4)
    swapped = closed_transport([pair[0], mirror * pair[1], pair[-1]])
    pair_back = closed_transport(pair).T
    assert mp.norm(swapped - pair_back) < mp.mpf("1e-44")
    relative = closed_transport(triple) * swapped
    amplified = abs(oriented_chord_signal(relative**repetitions, pair[0], pair[-1]))
    normalized = amplified / (repetitions * clock)
    assert abs(normalized - c / (c*c + 2)**mp.mpf("1.5")) < mp.mpf("0.00001")
    amplified_readings.append(amplified)
    print(f"clock={clock} C={c} amplified={mp.nstr(amplified, 12)}")
assert all(u > v for u, v in zip(amplified_readings, amplified_readings[1:]))
