"""直接从球壳平方弦长，用整数和有理数验证十方环的全部近素数幂与三十度读数。"""
from fractions import Fraction as Q
from math import comb, isqrt

R = 867
BITS = 36
TERMS = 24


def arc(chord, bits=BITS, terms=TERMS):
    # x=sin(theta/2)。先包住平方根，再算 arcsin 的正项展开。
    unit = 1 << bits
    k = isqrt(chord*unit**2//(4*R))
    assert 4*R*k*k <= chord*unit**2 < 4*R*(k+1)**2
    limits = []
    for x in (Q(k, unit), Q(k+1, unit)):
        limits.append(2*sum(Q(comb(2*j, j), 4**j*(2*j+1))*x**(2*j+1)
                            for j in range(terms)))
    upper = Q(k+1, unit)
    return limits[0], limits[1]+2*upper**(2*terms+1)/(1-upper**2)


def log_unit(value):
    # log(value) = 2 atanh((value-1)/(value+1))，此处 1<=value<=2。
    z = (value-1)/(value+1)
    assert 0 <= z <= Q(1,3)
    prefix = 2*sum(z**(2*j+1)/(2*j+1) for j in range(TERMS))
    return prefix, prefix+2*z**(2*TERMS+1)/((2*TERMS+1)*(1-z*z))


def plus(a,b):
    return a[0]+b[0], a[1]+b[1]


def times(k,a):
    return tuple(sorted((k*a[0], k*a[1])))


def absolute(a):
    return (0 if a[0] <= 0 <= a[1] else min(abs(a[0]), abs(a[1])), max(abs(a[0]), abs(a[1])))


def prime_power(n):
    d = next((j for j in range(2,isqrt(n)+1) if n%j==0), n)
    while n%d==0:
        n //= d
    return n==1


def harmonics(r,i):
    return Q((-1)**abs(i)*comb(2*r,r+i),4**r) if abs(i)<=r else Q(0)


def verify():
    lengths = {d: arc(d) for d in (244,724,804)}
    a,b = (plus(lengths[d], times(-1,lengths[244])) for d in (724,804))
    log2 = log_unit(Q(2))

    def logn(n):
        k = n.bit_length()-1
        return plus(times(k,log2), log_unit(Q(n,1<<k)))

    atoms = [(n,logn(n)) for n in range(2,40) if prime_power(n)]
    nearest = []
    for i in range(3):
        for j in range(-2,3):
            if (i,j)<=(0,0):
                continue
            freq = times(2,absolute(plus(times(i,a), times(j,b))))
            assert Q(1,16)<freq[0] and freq[1]+Q(1,16)<logn(40)[0]
            p = 16*harmonics(1,i)*harmonics(1,j)+32*(harmonics(2,i)*harmonics(1,j)
                                                     +harmonics(1,i)*harmonics(2,j))
            q = -64*harmonics(2,i)*harmonics(2,j)
            for n,center in atoms:
                gap = absolute(plus(freq,times(-1,center)))
                if gap[1] < Q(1,16):
                    nearest.append((gap,n,p,q))
                else:
                    assert gap[0] > Q(1,16)

    nearest.sort()
    assert all(x[0][1]<y[0][0] for x,y in zip(nearest,nearest[1:]))
    assert [v[1:] for v in nearest] == [
        (13,Q(-1,2),1), (2,Q(-1,2),1), (5,1,Q(-3,2)), (3,Q(-1,2),1), (32,0,Q(-1,4))]
    assert nearest[1][0][1] < Q(1,32) < nearest[2][0][0]
    for (lo,hi),n,p,q in nearest:
        low, high = lo*10**7, hi*10**7
        bottom = low.numerator//low.denominator
        top = -((-high.numerator)//high.denominator)
        assert top-bottom<=2
        print(n, "频差的千万分之一整数包围", bottom,top,"余弦项一次、二次系数", p,q)
    # 任一已入带的正原子权都乘同一个 s²-s/2，配方只用有理数。
    p,q = nearest[0][2:]
    assert -p/(2*q)==Q(1,4)
    origin = (1,5,29)
    ends = ((13,23,13), (23,13,13))
    axes = [tuple(origin[(j+1)%3]*p[(j+2)%3]-origin[(j+2)%3]*p[(j+1)%3]
                  for j in range(3)) for p in ends]
    dot = lambda a, b: sum(x*y for x,y in zip(a,b))
    geosine = 1-Q(dot(*axes)**2, dot(axes[0],axes[0])*dot(axes[1],axes[1]))
    assert geosine == Q(3822025,12563572) > Q(1,4)
    print("极小夹角的平方正弦与原壳值",Q(1,4),geosine)


if __name__ == "__main__":
    verify()
