"""Exact ambiguity test for absolute lag measurements with an orthogonal first step."""
from fractions import Fraction as Q


def fourth(s,u):
    return u/(1+s)+2*s*s-1


def fifth_squared(s,u):
    return u*(4*s-1+u/(1+s)**2)**2


def check():
    checked=0
    for denominator in range(2,26):
        for i in range(1,denominator):
            beta=Q(i,denominator)
            for j in range(1,denominator):
                gamma=Q(j,denominator)
                if gamma>1-beta**2:continue
                u=gamma**2
                assert (abs(fourth(beta,u)),fifth_squared(beta,u))!=(abs(fourth(-beta,u)),fifth_squared(-beta,u))
                checked+=1
    beta,u=Q(1,2),Q(3,8)
    assert fourth(beta,u)==Q(-1,4) and fourth(-beta,u)==Q(1,4)
    assert fifth_squared(beta,u)==u*Q(7,6)**2
    assert fifth_squared(-beta,u)==u*Q(3,2)**2
    assert fourth(beta,Q(1,4))==Q(-1,3) and fourth(-beta,Q(1,4))==0
    for t in range(1,9):
        for r in range(t+1):
            for v in range(t+1):
                a=t*v-(t-r)*(t-2*r)
                b=(t+r)*v-(t-r)**2
                assert t*b-(t+r)*a==-2*r*r*(t-r)
    print(f'{checked} candidate pairs, rational squared-lag witness and integer elimination checked.')


if __name__=='__main__':
    check()
