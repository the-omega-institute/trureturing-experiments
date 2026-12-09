"""Exact quaternion Gram feasibility and rational dual certificate."""
from fractions import Fraction as Q


def matrix_product(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def transpose(a):
    return tuple(zip(*a))


def diagonal(values):
    return tuple(tuple(value if i == j else Q(0) for j in range(len(values)))
                 for i, value in enumerate(values))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def quadratic(m, q):
    return dot(q, tuple(dot(row, q) for row in m))


def coefficients(d):
    result = []
    for i, j, k in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]:
        m = [[Q(0) for _ in range(4)] for _ in range(4)]
        m[0][i] = m[i][0] = d[j-1]+d[k-1]
        m[j][k] = m[k][j] = d[j-1]-d[k-1]
        result.append(tuple(tuple(row) for row in m))
    return result


def rotation(q):
    a, b, c, d = q
    return (
        (a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)),
        (2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)),
        (2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d),
    )


def axial(a):
    return (a[2][1]-a[1][2], a[0][2]-a[2][0], a[1][0]-a[0][1])


def replay():
    quaternions = [(1,0,0,0),(0,1,0,0),(Q(1,2),)*4,
                   (Q(3,5),Q(4,5),0,0),(0,Q(1,3),Q(2,3),Q(2,3))]
    for d in [(1,2,3),(0,2,3),(0,0,0)]:
        ms = coefficients(d)
        for q in quaternions:
            assert dot(q,q) == 1
            o = rotation(q)
            assert matrix_product(transpose(o),o) == diagonal((1,1,1))
            a = matrix_product(o,diagonal(d))
            assert matrix_product(transpose(a),a) == diagonal(tuple(x*x for x in d))
            assert axial(a) == tuple(quadratic(m,q) for m in ms)

    d = (Q(1,4),Q(1,12),Q(1,6))
    w = (Q(0),-Q(5,16),-Q(5,16))
    ms = coefficients(d)
    normal = (Q(0),-Q(4,5),-Q(3,5))
    t = Q(5,12)
    h = tuple(tuple(sum(normal[k]*ms[k][i][j] for k in range(3))
                    for j in range(4)) for i in range(4))
    c = ((-Q(1,3),-Q(1,5)),(-Q(1,10),Q(1,15)))
    assert h == ((0,0,*c[0]),(0,0,*c[1]),(c[0][0],c[1][0],0,0),
                 (c[0][1],c[1][1],0,0))
    cc = matrix_product(c,transpose(c))
    schur = tuple(tuple(t*t*(i==j)-cc[i][j] for j in range(2)) for i in range(2))
    assert schur == ((Q(9,400),-Q(1,50)),(-Q(1,50),Q(191,1200)))
    det = schur[0][0]*schur[1][1]-schur[0][1]**2
    assert schur[0][0] > 0 and det == Q(509,160000) > 0
    assert t-dot(normal,w) == -Q(1,48)

    ms = coefficients((1,2,3))
    u = (Q(1),Q(0),Q(0),Q(0))
    v = (Q(0),Q(1,3),Q(2,3),Q(2,3))
    fv = tuple(quadratic(m,v) for m in ms)
    l = tuple(dot(u,tuple(dot(row,v) for row in m)) for m in ms)
    assert fv == (-Q(8,9),Q(8,9),-Q(4,9))
    assert l == (Q(5,3),Q(8,3),Q(2))
    assert fv[0]*l[1]-fv[1]*l[0] != 0
    print("quaternion Gram map, exact SDP dual separator, and rank-two range obstruction passed")


if __name__ == "__main__":
    replay()
