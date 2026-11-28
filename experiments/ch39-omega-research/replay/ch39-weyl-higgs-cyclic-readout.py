"""用实际单代外尔与希格斯规范包检验有向有限循环谱的可辨识性。"""
from itertools import combinations
from math import gcd

from flint import fmpz_mat


def columns(a,b):
    # S(U(2)×U(3)) 的两个定义表示为 A、B。
    return ([x+y for x in a for y in b], [x+y for x,y in combinations(b,2)],
            [-y for y in b], [-x for x in a], [sum(a)], list(a))


def histogram(n,col):
    return [sum(w%n==j for w in col) for j in range(n)]


def matrix(n,a,b,sterile=False):
    cols = list(columns(a,b))
    if sterile:
        cols.append([0])
    return fmpz_mat([histogram(n,col) for col in cols]).transpose()


def check(sterile):
    # 共轭对角化后五个整数是本原 n 次单位根的指数。
    oriented = (7,(1,1),(0,1,4)) if sterile else (6,(0,1),(1,1,3))
    real = (10,(1,1),(1,2,5)) if sterile else (8,(1,1),(0,2,4))
    for signed,(n,a,b) in ((False,oriented),(True,real)):
        assert (sum(a)+sum(b))%n==0 and gcd(n,*a,*b)==1
        m = matrix(n,a,b,sterile)
        if signed:
            rows = [[m[i,j]+(m[(-i)%n,j] if i!=(-i)%n else 0) for j in range(m.ncols())]
                    for i in range(n//2+1)]
            assert all(row[3]==row[5] for row in rows)
            assert fmpz_mat(rows).rank()==m.ncols()-1
            dims = [len(col) for col in columns(a,b)]+([1] if sterile else [])
            rows.append([v if j==5 else -v for j,v in enumerate(dims)])
            m = fmpz_mat(rows)
        assert m.ncols()==m.nrows()==6+int(sterile) and m.det()!=0
        weights = fmpz_mat([[j+1] for j in range(m.ncols())])
        assert m.solve(m*weights)==weights
        print("含无荷单态、伴随宇称、循环元素阶、恢复矩阵行列式",sterile,signed,n,m.det())


if __name__=="__main__":
    check(False)
    check(True)
