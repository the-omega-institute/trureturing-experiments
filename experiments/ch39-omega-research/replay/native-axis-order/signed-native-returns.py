"""Exact signed return counts of ordered native bilateral words."""
from itertools import product


def mul(l, r):
    a, b, c, d = l
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def sign(value):
    return (value > 0)-(value < 0)


def run(depth):
    letters = [(1, *s) for s in product((1, -1), repeat=3)]
    axes = [tuple(s if i == j else 0 for i in range(4)) for j in range(4) for s in (-2, 2)]
    halves = list(product((1, -1), repeat=4))
    units = axes+halves
    edges = {}
    for v in units:
        edges[v] = []
        for g in letters:
            raw = mul(g, v)
            assert not any(c % 2 for c in raw)
            result = tuple(c//2 for c in raw)
            assert result in units
            edges[v].append(result)
        def e(q):
            return sign(q[0]) if q in axes else 0
        def d(q):
            return sign(q[0]) if q in halves else 0
        assert sum(map(e, edges[v])) == d(v)
        assert sum(map(d, edges[v])) == 8*e(v)+2*d(v)
    counts = {q: int(q == (2,0,0,0)) for q in units}
    for k in range(depth+1):
        total = sum(counts.values())
        pos = sum(counts[q] for q in halves if q[0] > 0)
        neg = sum(counts[q] for q in halves if q[0] < 0)
        assert total == 8**k
        assert 3*(pos-neg) == 4*(4**k-(-2)**k)
        if k:
            assert pos+neg == 2**(k-1)*(pos-neg)
            yes, no = pos**2+neg**2, 2*pos*neg
            assert (yes-no)*4**(k-1) == (yes+no)
            if k == 2:
                assert (yes, no) == (640,384)
        following = dict.fromkeys(units, 0)
        for a in units:
            for b in edges[a]:
                following[b] += counts[a]
        counts = following
    print(f'{len(units)*len(letters)} exact successors; signed word counts through depth {depth}.')

if __name__ == '__main__':
    run(80)
