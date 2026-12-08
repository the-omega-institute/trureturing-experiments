"""Enclose the limiting branch and replay equal-angle physical mountings."""

from pathlib import Path
import runpy

from mpmath import iv, mp


iv.dps = 45


def length_gap(c, sqrt):
    mu = (sqrt(2) - 1) / 2
    delta = 1 / 2 - mu * mu

    def scale(k):
        return sqrt(mu * mu + delta * k * k)

    def scale_prime(k):
        return delta * k / scale(k)

    q = c * c
    discriminant = sqrt(q - 4)
    b = sqrt((q + 2 + c * discriminant) / 2)
    area = sqrt(1 + 2 * q)
    a = area / b
    v = 1 / sqrt(1 + q)
    u = c * v
    f = 2 * u
    k = f / b
    gap = scale(u) + mu + c * scale(v) - a * mu - b * scale(k)

    b_prime = (2 * c + discriminant + q / discriminant) / (4 * b)
    a_prime = 2 * c / (area * b) - a * b_prime / b
    u_prime = v * v * v
    k_prime = (2 * u_prime - k * b_prime) / b
    derivative = (
        scale_prime(u) * u_prime + scale(v) - c * c * scale_prime(v) * u_prime
        - mu * a_prime - b_prime * scale(k) - b * scale_prime(k) * k_prime
    )
    return gap, derivative, b


lo, hi = iv.mpf("2.2"), iv.mpf("2.5")
first, _, b_at_lo = length_gap(lo, iv.sqrt)
last, _, _ = length_gap(hi, iv.sqrt)
assert b_at_lo > 2
assert iv.mpf("-0.00520") < first < iv.mpf("-0.00519")
assert iv.mpf("0.01708") < last < iv.mpf("0.01710")

for index in range(2200, 2500):
    domain = iv.mpf([str(index), str(index + 1)]) / 1000
    _, derivative, _ = length_gap(domain, iv.sqrt)
    assert derivative > iv.mpf("0.05"), (domain, derivative)

root_lo = "2.2612795012843954"
root_hi = "2.2612795012843957"
assert length_gap(iv.mpf(root_lo), iv.sqrt)[0] < 0
assert length_gap(iv.mpf(root_hi), iv.sqrt)[0] > 0
c_interval = iv.mpf([root_lo, root_hi])
c_squared = c_interval * c_interval
latitude_sine = c_interval / iv.sqrt((c_squared + 2) * (1 + 2 * c_squared))
tilt_interval = 90 * iv.atan2(latitude_sine, iv.sqrt(1 - latitude_sine * latitude_sine)) / iv.pi
assert iv.mpf("7.3287298037309") < tilt_interval < iv.mpf("7.3287298037311")

mp.dps = 45
root = mp.findroot(lambda c: length_gap(c, mp.sqrt)[0], (mp.mpf("2.2"), mp.mpf("2.5")))
latitude = mp.asin(root / mp.sqrt((root * root + 2) * (1 + 2 * root * root)))
print("PASS. Certified the limiting length bracket and positive derivative on 300 subintervals.")
print("C_* =", mp.nstr(root, 17))
print("Limiting common-frame tilt threshold in degrees =", mp.nstr(mp.degrees(latitude) / 2, 14))

geometry = runpy.run_path(str(Path(__file__).with_name("orthogonal-mounted-echo-replay.py")))
mounting = geometry["mounting"]
dot = geometry["dot"]
unit = geometry["unit"]
oriented_chord_signal = geometry["oriented_chord_signal"]


def return_matched_pair(t, shape):
    short = 2 * mp.sin(t / 2)**2
    long = 2 * mp.sin(shape * t / 2)**2
    sigma_three = short * short * long
    pair_sum = 2 * short + long - sigma_three / 2
    pair_product = short * short + 2 * short * long - 3 * sigma_three / 2
    root_gap = mp.sqrt(pair_sum**2 - 4 * pair_product)
    deficits = ((pair_sum - root_gap) / 2, (pair_sum + root_gap) / 2)
    return tuple(2 * mp.asin(mp.sqrt(deficit / 2)) for deficit in deficits)


def match_at_scale(t, shape):
    return mounting(t, shape, return_matched_pair(t, shape))


def closed_transport(vertices):
    rotation = mp.eye(4)
    for n, p in zip(vertices, vertices[1:] + vertices[:1]):
        b = p*n.T - n*p.T
        rotation = (mp.eye(4) + b + b*b/(1 + dot(n, p))) * rotation
    return rotation


for t in (mp.mpf("0.01"), mp.mpf("0.002")):
    C = mp.findroot(lambda c: match_at_scale(t, c)[0], (mp.mpf("2.2"), mp.mpf("2.5")))
    gap, triple, pair, latitude_axis = match_at_scale(t, C)
    pair_rotation = closed_transport(pair)
    triple_rotation = closed_transport(triple)
    midpoint = unit(pair[0] + pair[-1])
    mirror = 2 * midpoint * midpoint.T - mp.eye(4)
    swapped_rotation = closed_transport([pair[0], mirror*pair[1], pair[-1]])
    chord_pair = oriented_chord_signal(pair_rotation, pair[0], pair[-1])
    chord_triple = oriented_chord_signal(triple_rotation, pair[0], pair[-1])
    closure_cosine = dot(pair[0], pair[-1])
    trace = sum(pair_rotation[i, i] for i in range(4))
    sine = mp.sqrt(1 - ((trace - 2)/2)**2)
    expected_chord = mp.sin(t)**2 * mp.sin(C*t) / (2 * mp.sqrt(1 - closure_cosine**2))
    assert abs(gap) < mp.mpf("1e-44")
    assert abs(sum(triple_rotation[i, i] for i in range(4)) - trace) < mp.mpf("1e-44")
    assert mp.norm(swapped_rotation - pair_rotation.T) < mp.mpf("1e-44")
    assert abs(chord_pair) < mp.mpf("1e-44")
    assert abs(abs(chord_triple) - expected_chord) < mp.mpf("1e-44")
    observed_cap = mp.degrees(mp.asin(abs(chord_triple)/sine)) / 2
    relative = triple_rotation * swapped_rotation
    repetitions = int(mp.floor(mp.mpf("0.1") / t**2))
    amplified = oriented_chord_signal(relative**repetitions, pair[0], pair[-1])
    assert amplified > mp.mpf("0.04")
    print(f"t={t} C={mp.nstr(C, 16)} axial={mp.nstr(chord_triple, 12)} "
          f"equal-angle tilt cap={mp.nstr(observed_cap, 12)} degrees "
          f"amplified={mp.nstr(amplified, 12)}")
