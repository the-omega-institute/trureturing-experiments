"""有限循环三形式的整数傅里叶投影和给定奇拓扑扇区倍率。"""
from fractions import Fraction as Q
from itertools import product


def full_coefficients(cells,degree):
    weights = [(1-Q(k,degree+1))**cells for k in range(1,degree+1)]
    return 2*sum(weights), 2*sum((-1)**k*v for k,v in enumerate(weights,1))


def verify():
    for n,k,target in ((1,8,Q(1,3)),(4,18,Q(1,2)),(7,90,Q(1,7)),(12,128,Q(2,9))):
        even,odd = full_coefficients(n,k)
        assert k+1 > (n+1)/target
        strength = (1-target)/(target*even-odd)
        assert 0<strength<1
        assert (1+strength*odd)/(1+strength*even)==target
        assert odd<=0 and even>=2*(Q(k+1,n+1)-1)
    # 四个顶胞的连通对偶方圈上，四个三面独立求和精确筛出常数频率。
    degree = 2
    modulus = 2*degree+1
    frequencies = range(-degree,degree+1)
    surviving = [ks for ks in product(frequencies,repeat=4)
                 if all((ks[i]-ks[i-1])%modulus==0 for i in range(4))]
    assert surviving==[(k,)*4 for k in frequencies]
    # 整数拓扑上链可只用每面一个比特；对四胞方圈逐配置求和。
    eta = Q(3,4)
    for defect in product((0,1),repeat=4):
        value = Q(0)
        for fields in product((0,1),repeat=4):
            weight = Q(1)
            for i in range(4):
                parity = (fields[i-1]+fields[i]+defect[i])%2
                weight *= 1+eta*(-1)**parity
            value += weight/16
        assert value == 1+eta**4*(-1)**sum(defect)
    print("有限三面求和仅保留共同频率，四组给定的有理奇扇区倍率逐项精确复现。")


if __name__=="__main__":
    verify()
