from fractions import Fraction as F
from itertools import product as words


def product(a, b):
    w, x, y, z = a
    r, i, j, k = b
    return (
        w * r - x * i - y * j - z * k,
        w * i + x * r + y * k - z * j,
        w * j - x * k + y * r + z * i,
        w * k + x * j - y * i + z * r,
    )


def conjugate(q):
    w, x, y, z = q
    return w, -x, -y, -z


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def combination(coefficients, vectors):
    return tuple(sum(c * v[i] for c, v in zip(coefficients, vectors)) for i in range(4))


def square_transport(frame):
    vertices = tuple(combination(row, frame) for row in square)
    assert all(dot(vertex, vertex) == 2 for vertex in vertices)
    assert all(abs(vertex[0]) < half_cosine for vertex in vertices)
    transport = identity
    for source, target in zip(vertices, vertices[1:] + vertices[:1]):
        assert dot(source, target) / 2 == cosine
        w, x, y, z = product(conjugate(source), target)
        rotation = ((2 + w) / divisor, -x / divisor, -y / divisor, -z / divisor)
        assert dot(rotation, rotation) == 1
        transport = product(rotation, transport)
    assert dot(transport, transport) == 1
    return transport


half_cosine = F(24, 25)
half_sine = F(7, 25)
cosine = half_cosine**2 - half_sine**2
sine = 2 * half_cosine * half_sine
divisor = 4 * half_cosine
identity = (F(1), F(0), F(0), F(0))
frame = tuple(tuple(map(F, row)) for row in (
    (0, 1, 1, 0), (0, 1, -1, 0), (1, 0, 0, 1), (1, 0, 0, -1),
))
square = (
    (1, 0, 0, 0),
    (cosine, sine, 0, 0),
    (cosine**2, sine * cosine, sine * cosine, sine**2),
    (cosine, 0, sine, 0),
)
assert cosine > 0 and cosine**2 > F(1, 2)
left = square_transport(frame)
right = square_transport((frame[0], frame[1], frame[3], frame[2]))
assert 0 < left[0] < 1 and 0 < right[0] < 1
orders = product(left, right), product(right, left)
assert orders[0] != orders[1]
assert orders[0] != tuple(-x for x in orders[1])

half_units = [tuple(F(value, 2) for value in (1, *signs)) for signs in words((-1, 1), repeat=3)]
left_factor, right_factor = list(words(half_units, repeat=2))[54]
gate_outputs = [product(product(left_factor, q), conjugate(right_factor)) for q in orders]
overlap = dot(orders[0], gate_outputs[0])
assert overlap == dot(orders[1], gate_outputs[1]) and 0 < overlap < 1
unit_i = (0, 1, 0, 0)
hopf_k = [product(product(q, unit_i), conjugate(q))[3] for q in gate_outputs]
assert hopf_k[0] - hopf_k[1] == F(1717373006626987809792, 23283064365386962890625)

if __name__ == '__main__':
    print('Normal edge cosine =', cosine)
    print('Left return =', left)
    print('Right return =', right)
    print('Two orders squared signed distance =', sum((x - y)**2 for x, y in zip(*orders)))
    print('Address 55 common overlap =', overlap)
    print('Address 55 Hopf k-coordinate gap =', hopf_k[0] - hopf_k[1])
