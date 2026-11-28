"""在两个四面体边界的乘积上精确复算图边输运未记录的四维指标。"""
from collections import Counter
from itertools import combinations, product


def product_cycle():
    # 每个有向三角形对的乘积用六条单调格路分割。
    triangles = []
    for missing in range(4):
        vertices = tuple(i for i in range(4) if i != missing)
        triangles.append((vertices, (-1)**missing))
    chain = Counter()
    for (first, orientation), (second, other) in product(triangles, repeat=2):
        for positions in combinations(range(4), 2):
            i, j = 0, 0
            simplex = [(first[i], second[j])]
            for step in range(4):
                if step in positions:
                    i += 1
                else:
                    j += 1
                simplex.append((first[i], second[j]))
            inversions = sum(positions)-1
            chain[tuple(simplex)] += orientation*other*(-1)**inversions
    return chain


def boundary(simplex):
    for i in range(len(simplex)):
        yield simplex[:i] + simplex[i+1:], (-1)**i


def flux(simplex, axis):
    return int(tuple(v[axis] for v in simplex) == (1, 2, 3))


def verify():
    cycle = product_cycle()
    assert len(cycle) == 96 and all(abs(w) == 1 for w in cycle.values())
    faces = Counter()
    for simplex, weight in cycle.items():
        for face, sign in boundary(simplex):
            faces[face] += sign*weight
    assert all(w == 0 for w in faces.values())
    for face in faces:
        for axis in (0, 1):
            assert sum(sign*flux(triangle,axis) for triangle,sign in boundary(face)) == 0
    pairing = [[sum(w*flux(s[:3],a)*flux(s[2:],b) for s,w in cycle.items())
                for b in (0,1)] for a in (0,1)]
    assert pairing == [[0,1],[1,0]]
    print("四维单形数、两张整系数面通量的杯积配对", len(cycle), pairing)
    for row in ((-2,-2,4), (-9,4,5)):
        d = sum(k*k for k in row)
        indices = []
        for m,n in ((0,0), (1,1), (1,-1), (2,3)):
            square = sum(w*(m*flux(s[:3],0)+n*flux(s[:3],1))
                         *(m*flux(s[2:],0)+n*flux(s[2:],1)) for s,w in cycle.items())
            assert d*square == 2*m*n*d
            indices.append(d*square//2)
        print("色型和四个面通量扇区的指标", row, indices)


if __name__ == "__main__":
    verify()
