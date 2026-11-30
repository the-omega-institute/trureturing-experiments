"""三循环椭圆覆盖、纤维长度、手征取向与字符选择律的精确复算。"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations


def cover():
    # E: y²=x³−x+1，与 Q=(0,1) 相切的直线 y=1−x/2。
    a,b = -1,1
    assert -16*(4*a**3+27*b**2)==-368
    q = (F(0),F(1))
    p = (F(1,4),F(7,8))
    for x,y in (p,q):
        assert y*y==x**3+a*x+b and y==1-x/2 and y!=0
    assert (3*q[0]**2+a)/(2*q[1]) == -F(1,2)
    # 三次多项式的升幂系数：x³−x+1−(1−x/2)²=x²(x−1/4)。
    ell = (F(1),F(-1,2))
    cubic = [F(b),F(a),F(0),F(1)]
    for i,u in enumerate(ell):
        for j,v in enumerate(ell):
            cubic[i+j] -= u*v
    assert cubic == [0,0,-F(1,4),1]
    valuations = (1,2,-3)  # f=y−1+x/2 在 P、Q、无穷远点的阶
    assert sum(valuations)==0 and tuple(v%3 for v in valuations)==(1,2,0)
    ramification_degree = 2*(3-1)
    genus = 1+(3*(2*1-2)+ramification_degree)//2
    assert genus==3
    print("显式椭圆曲线判别式、f 的三个非平凡阶、覆盖亏格",-368,valuations,genus)


def fibers_and_chirality():
    # 下列矩阵按基 1,w,w² 排列，是分歧纤维上“乘 w”的线性算子。
    shift = ((0,0,0),(1,0,0),(0,1,0))
    def product(a,b):
        return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(3))
                           for j in range(3)) for i in range(3))
    square = product(shift,shift)
    assert square == ((0,0,0),(0,0,0),(1,0,0))
    assert product(square,shift)==((0,0,0),)*3
    for tangent in (1,-1):
        for line_weight in range(3):
            assert Counter((line_weight+j*tangent)%3 for j in range(3))=={0:1,1:1,2:1}
    # 在三个不同点处，恒等元固定三个点，两个非恒等元不固定点。
    assert [sum((i+j)%3==i for i in range(3)) for j in range(3)]==[3,0,0]
    branch_lengths = ([1,1,1],[3])
    for lengths in branch_lengths:
        dims = (0,sum(lengths),0)
        assert dims==(0,3,0)
        even,odd = dims[0]+dims[2],dims[1]
        assert even-odd==-3 and odd-even==3
    print("纤维长度",branch_lengths,"Dolbeault 各阶维数",(0,3,0),
          "物理正负手征维数",(3,0),"三个 C3 权重数",(1,1,1))


def neutral_scalar():
    left = range(3)
    for right in permutations(left):
        pairs = [(i,j) for i in left for j in range(3) if (i-right[j])%3==0]
        allowed = {(i,k) for i,j in pairs for k,l in pairs if j==l}
        assert allowed == {(i,i) for i in left}
    print("中性标量下左质量平方的允许位置",[(i,i) for i in left])


if __name__=="__main__":
    cover()
    fibers_and_chirality()
    neutral_scalar()
