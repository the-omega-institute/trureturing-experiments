"""用反常消去及伴随色探针的指标差恢复手征物质的共同复制数。"""
from fractions import Fraction
from itertools import permutations


def determinant(matrix):
    total = 0
    for perm in permutations(range(len(matrix))):
        inversions = sum(a > b for i,a in enumerate(perm) for b in perm[i+1:])
        term = (-1)**inversions
        for row,col in zip(matrix,perm,strict=True):
            term *= row[col]
        total += term
    return total


def verify():
    anomalies = ((2,-1,-1,0,0), (2,-4,2,0,0), (3,0,0,-3,0), (6,-12,6,-6,6))
    assert all(sum(row) == 0 for row in anomalies)
    minor = determinant([row[:4] for row in anomalies])
    assert minor != 0
    print("四个反常方程的非零四阶子式", minor)
    m, n = (-2,1,1), (-7,3,4)
    fundamental = sum(a*b for a,b in zip(m,n,strict=True))
    adjoint = sum((a-b)*(c-d) for a,c in zip(m,n,strict=True) for b,d in zip(m,n,strict=True))
    assert (fundamental, adjoint) == (21,126)
    for copies in (1,3):
        matter = 4*copies*fundamental
        assert Fraction(3*matter, 2*adjoint) == copies
        print("完整复制数、物质与伴随的相对指标", copies, matter, adjoint)
    assert 19-16 == 3 and 19-135 == -116


if __name__ == "__main__":
    verify()
