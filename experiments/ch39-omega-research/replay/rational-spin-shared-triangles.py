from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name('rational-spin-two-squares.py')))
product, conjugate, dot, combination = (shared[key] for key in ('product', 'conjugate', 'dot', 'combination'))
identity, frame = shared['identity'], shared['frame']
cosine, sine = F(119, 169), F(120, 169)
other_cosine = F(3713, 4225)
half_cosine, other_half_cosine = F(12, 13), F(63, 65)
assert cosine**2+sine**2 == 1
assert 4273**2+364**2+3640**2 == 5625**2
assert other_cosine == cosine**2 + sine**2 * F(4273, 5625)
assert (1+cosine)/2 == half_cosine**2 and (1+other_cosine)/2 == other_half_cosine**2


def loop(vertices):
    spin = identity
    overlap_list = []
    for source, target, a in zip(vertices, vertices[1:] + vertices[:1],
                                 (half_cosine, other_half_cosine, half_cosine)):
        overlap_list.append(dot(source, target) / 2)
        scalar, i, j, k = product(conjugate(source), target)
        factor = tuple(value / (4*a) for value in (2+scalar, -i, -j, -k))
        assert dot(factor, factor) == 1
        spin = product(factor, spin)
    assert overlap_list == [cosine, other_cosine, cosine]
    return spin


root = frame[0]
first = combination((cosine, sine, 0, 0), frame)
last_left = combination((cosine, sine*F(4273, 5625), sine*F(364, 5625), sine*F(3640, 5625)), frame)
last_right = (*last_left[:3], -last_left[3])
vertices = (root, first, last_left, last_right)
assert len(set(vertices)) == 4
assert all(dot(vertex, vertex) == 2 and abs(vertex[0]) < half_cosine for vertex in vertices)
left = loop((root, first, last_left))
right = loop((root, first, last_right))
assert left == tuple(F(value, 405) for value in (403, 40, -4, 0))
assert right == tuple(F(value, 405) for value in (403, 4, -40, 0))
left_first = product(left, right)
right_first = product(right, left)
assert left_first != right_first and left_first != tuple(-value for value in right_first)
assert (1 + dot(left_first, right_first)) / 2 == 1 - F(176, 18225)**2
outputs = [product(product(shared['left_factor'], value), conjugate(shared['right_factor']))
           for value in (left_first, right_first)]
overlap = dot(left_first, outputs[0])
assert overlap == dot(right_first, outputs[1]) == F(8652806699, 8968066875)
hopf_k = [product(product(value, (0, 1, 0, 0)), conjugate(value))[3] for value in outputs]
assert hopf_k[0] - hopf_k[1] == F(-114110656, 2989355625)


if __name__ == '__main__':
    print('Rational signed transports:', left, right)
    print('Native address 55 common overlap:', overlap)
    print('Exact Hopf k-coordinate difference:', hopf_k[0] - hopf_k[1])
