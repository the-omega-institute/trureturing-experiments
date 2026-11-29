"""两个正质量间的一个中性行列式比反演所有隐藏环长。"""
from fractions import Fraction
from math import isqrt, lcm, prod

from flint import fmpq, fmpq_mat


def determinant_ratio(lengths):
    size = sum(lengths)
    encoded = prod(3**length+1 for length in lengths)
    return Fraction(encoded**2,3**size)


def recover(size,ratio):
    square = ratio*3**size
    assert square.denominator==1
    encoded = isqrt(square.numerator)
    assert encoded**2==square
    found = []
    for length in range(size,2,-1):
        factor = 3**length+1
        while encoded%factor==0:
            found.append(length)
            encoded //= factor
    assert encoded==1 and sum(found)==size
    return tuple(reversed(found))


def matrix(length,b):
    A = fmpq_mat(length,length)
    for i in range(length):
        A[i,i] = 3+b
        A[i,(i+1)%length] = A[i,(i-1)%length] = -1
    return A


def verify():
    low,high = fmpq(1,3),fmpq(55,9)
    for length in range(3,24):
        A,B = matrix(length,low),matrix(length,high)
        assert B.det()/A.det()==fmpq((3**length+1)**2,3**length)
        inv = A.inv()
        trace = sum(inv[i,i] for i in range(length))
        assert trace==fmpq(3*length,8)*(1+fmpq(2,3**length-1))

    # Enumerate all partitions into cycles of length >= 3 below the collision.
    limit = 59
    denominator = lcm(*(3**i-1 for i in range(3,limit+1)))
    units = {i:i*(denominator//(3**i-1)) for i in range(3,limit+1)}
    traces = [set() for _ in range(limit+1)]
    def visit(lengths,size,score,least):
        assert score not in traces[size]
        traces[size].add(score)
        assert recover(size,determinant_ratio(lengths))==lengths
        for i in range(least,limit+1-size):
            visit((*lengths,i),size+i,score+units[i],i)
    visit((),0,0,3)
    a,b = (3,)*6+(6,)*7,(4,)*15
    assert sum(a)==sum(b)==60
    def trace(lengths):
        return Fraction(3,8)*(sum(lengths)+2*sum(Fraction(i,3**i-1) for i in lengths))
    assert trace(a)==trace(b)
    assert recover(60,determinant_ratio(a))==a and recover(60,determinant_ratio(b))==b
    print("首个内部中性总 Green 迹碰撞的站数、共同精确读数",60,trace(a))
    print("已核对的 3 至 59 站分拆数",sum(map(len,traces))-1)
    for m in (3,10,20,30):
        ratio = determinant_ratio((m,m))/determinant_ratio((2*m,))
        T = 3**m
        assert ratio==Fraction((T+1)**4,(T*T+1)**2)
        print("隐藏站数、两个有限行列式比的相对差",2*m,float(ratio-1))


if __name__=="__main__":
    verify()
