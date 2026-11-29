"""核对临界网格的四平方壳、有限分母权重界与不同偏移模型的概率常数。"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt


def four_squares(n, j):
    target = n*n+j
    radius = min(2*n,isqrt(target))
    two = Counter(i*i+k*k for i in range(-radius,radius+1)
                           for k in range(-radius,radius+1))
    return sum(count*two[target-value] for value,count in two.items())


def jacobi(m):
    divisors = set()
    for a in range(1,isqrt(m)+1):
        if m%a == 0:
            divisors.update((a,m//a))
    return 8*sum(a for a in divisors if a%4)


def verify():
    for n in (8,15,16,32,105,128):
        for j in (-1,0,1):
            assert four_squares(n,j) == jacobi(n*n+j)
    assert [four_squares(16,j) for j in (-1,0,1)] == [3456,24,2064]
    assert [four_squares(105,j) for j in (-1,0,1)] == [18144,183768,136800]
    d = 7680//2
    difference_dimension = 4*(512-1)
    assert d > 1+difference_dimension//4 == 512
    q = Q(4095,4096)
    t = q**4
    assert 6/t < 7
    # 在二进分母 2^7000，单用 j=1 即可压住共同常场中的真空权重。
    assert 3*7**d*10**500 < 2**14000
    assert Q(20,27)**d < Q(1,10**500)
    fixed, common, separate = (q**k for k in (4*d,4*d-2,12803))
    assert Q(235069,10**7) < fixed < Q(235070,10**7)
    assert Q(235184,10**7) < common < Q(235185,10**7)
    assert Q(438880,10**7) < separate < Q(438881,10**7)
    assert 1-Q(1,10**500)-fixed > Q(9764,10000)
    assert separate-common > Q(2036,100000)
    shared_power = 4*d+2
    independent_power = 4*512+12803
    assert (shared_power,independent_power) == (15362,14851)
    assert shared_power-independent_power == 511
    # 一维闭盒上的商余数双射，两个端点也各出现一次。
    for n in (2,3,5):
        subdivisions = n*n
        counts = Counter(m*subdivisions+a for a in range(subdivisions)
                         for m in range(-2*n-1,2*n+1)
                         if abs(m*subdivisions+a) <= 2*n*subdivisions)
        assert counts == dict.fromkeys(range(-2*n*subdivisions,2*n*subdivisions+1),1)
    print("奇素数连乘、共享偏移、逐站偏移的极限百分数",
          *(round(float(100*v),9) for v in (fixed,common,separate)))
    print("二进分母下的概率下极限大于 1−10⁻⁵⁰⁰。")


if __name__ == "__main__":
    verify()
