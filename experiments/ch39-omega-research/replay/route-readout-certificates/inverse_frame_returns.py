"""Exact collision laws for transported cube routes followed by their inverses."""
from collections import Counter
from fractions import Fraction as Q
from tangent_shared_marker import cube_frames, transport


def rotation_class(matrix):
    trace = sum(matrix[i][i] for i in range(3))
    if trace == -1:
        return 'face' if all(matrix[i][j] == 0 for i in range(3)
                             for j in range(3) if i != j) else 'edge'
    return {3: 'identity', 1: 'quarter', 0: 'third'}[trace]


def run():
    group = list(cube_frames())
    identity = next(g for g in group if rotation_class(g) == 'identity')
    quarters = [g for g in group if rotation_class(g) == 'quarter']
    for t in map(Q, ('0', '1/4', '1/2', '3/4', '1')):
        slips = {identity: 1-t, **{u:t/6 for u in quarters}}
        expected = {'identity':1, 'face':1-4*t/3+2*t*t/3, 'quarter':1-4*t/3+5*t*t/9,
                    'third':1-2*t+4*t*t/3, 'edge':1-2*t+11*t*t/9}
        for route in group:
            masses = Counter()
            for frame, mass in slips.items():
                masses[transport(frame, route)] += mass
            collision = sum(p*p for p in masses.values())
            assert collision == expected[rotation_class(route)]
        if 0 < t < 1:
            assert all(expected['edge'] < p for k,p in expected.items() if k != 'edge')
        for alpha in map(Q, ('0', '2/7', '1')):
            edge = (1-alpha)*(1-expected['edge'])
            body = (1-alpha)*(1-expected['third'])
            delta = edge-body
            if not delta:
                assert edge == body == 0 and (alpha == 1 or t == 0)
            else:
                assert 18*delta/(edge+11*delta) == t
                assert (edge+11*delta)**2/(36*delta) == 1-alpha
    print('Five collision polynomials and exact two-rate inverse verified.')


if __name__ == '__main__':
    run()
