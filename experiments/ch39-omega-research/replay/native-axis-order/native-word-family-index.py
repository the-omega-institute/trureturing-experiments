"""Compare simultaneous native-word indices with full stacked Smith matrices."""
from itertools import combinations
from math import gcd, isqrt, lcm
from random import Random
from flint import fmpz_mat


def multiply(q, v):
    a,b,c,d=q
    w,x,y,z=v
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x,a*z+b*y-c*x+d*w)


def conjugate(q):
    return (q[0],-q[1],-q[2],-q[3])


def words(height):
    out=[]
    for m in range(2,isqrt(2*height)+1):
        for n in range(1,m):
            if gcd(m,n)!=1:
                continue
            g=gcd(m+n,m-n)
            if m*m+n*n!=g*height:
                continue
            r,s=(m+n)//g,(m-n)//g
            for sign in (-1,1):
                out.append((m*r,n*r,m*s,sign*n*s))
    return out


def verify(family,height):
    modulus=2*height*height
    basis=[tuple(int(j==i) for j in range(4)) for i in range(4)]
    row_matrix=[[coordinate for word in family for coordinate in multiply(e,conjugate(word))]
                for e in basis]
    diagonal=fmpz_mat(row_matrix).snf()
    actual=1
    for i in range(4):
        actual*=modulus//gcd(modulus,int(diagonal[i,i]))
    denominators=[modulus//gcd(modulus,*multiply(family[0],conjugate(word))) for word in family]
    combined=lcm(*denominators)
    predicted=modulus**2 * combined**2//gcd(2,combined)
    assert actual==predicted
    return actual


if __name__=="__main__":
    cases=0
    rng=Random(4069)
    for d in [5,13,17,25,65,85,125,325,1105]:
        candidates=words(d)
        if len(candidates)<=8:
            for count in range(1,len(candidates)+1):
                for family in combinations(candidates,count):
                    verify(family,d)
                    cases+=1
        else:
            for _ in range(80):
                verify(rng.sample(candidates,rng.randint(1,len(candidates))),d)
                cases+=1
    print("Stacked simultaneous Smith checks",cases)
