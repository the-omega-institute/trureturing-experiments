"""枚举归一化重子三重相位与三个轻子偶符号的有效子群，核对最低算符维数。"""
from collections import Counter
from itertools import combinations, product

ELEMENTS = [(b,x,y) for b in range(3) for x,y in product(range(2),repeat=2)]
IDENTITY = (0,0,0)


def add(a,b):
    return ((a[0]+b[0])%3,(a[1]+b[1])%2,(a[2]+b[2])%2)


def lepton_sign(g,j):
    return (g[1],g[2],g[1]^g[2])[j]


def verify_subgroups():
    small = []
    for size in (1,2,3,4,6,12):
        for rest in combinations(ELEMENTS[1:],size-1):
            group = frozenset((IDENTITY,*rest))
            if all(add(a,b) in group for a,b in product(group,repeat=2)):
                small.append(group)
    assert len(small)==10
    counts = Counter()
    for group in small:
        if (1,0,0) in group:
            counts["重子三重性"]+=1
            continue
        assert all(g[0]==0 for g in group)
        dimension_six = [j for j in range(3) if all(lepton_sign(g,j)==0 for g in group)]
        if dimension_six:
            counts[6]+=1
            continue
        assert len(group)==4
        # 每味奇偶相同，若总轻子数为奇数，只能是三味皆奇。
        allowed = [v for v in product(range(2),repeat=3) if sum(v)%2==1 and
                   all(sum(v[j]*lepton_sign(g,j) for j in range(3))%2==0 for g in group)]
        assert allowed==[(1,1,1)]
        counts[9]+=1
    assert counts=={6:4,9:1,"重子三重性":5}
    print("归一有效子群数及最低重子变化一局域项",len(small),dict(counts))


def verify_completion():
    # 两味差 U(1) 的左手轻子电荷，右手共轭单态取其相反数。
    charges = [(1,0),(-1,1),(0,-1)]
    assert {tuple(a%2 for a in pair) for pair in charges}=={(1,0),(1,1),(0,1)}
    for i in (0,1):
        assert sum(q[i] for q in charges)==0  # SU(2)^2 X 与 Y²X
        for j in (0,1):
            assert all(2*(-3)*q[i]*q[j]+6*q[i]*q[j]==0 for q in charges)  # 6Y
            for k in (0,1):
                assert all(2*q[i]*q[j]*q[k]-2*q[i]*q[j]*q[k]==0 for q in charges)
    # u^c d^c d^c L1 L2 e3^c：整数超荷、三倍重子数、工程维数。
    hyper=(-4,2,2,-3,-3,6)
    assert sum(hyper)==0 and sum((-1,-1,-1,0,0,0))==-3 and 6*3//2==9
    print("规范不变六费米子项的工程维数",9)


if __name__=="__main__":
    verify_subgroups()
    verify_completion()
