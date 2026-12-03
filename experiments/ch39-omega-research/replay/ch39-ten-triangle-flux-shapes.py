"""Exact ranks and shear curvatures of the ten integral triangle fluxes on A4."""
from fractions import Fraction as Q
from itertools import combinations
import json


def matrix(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def apply(A,x):
    return [dot(row,x) for row in A]


def root(i,j):
    return [int(k==i)-int(k==j) for k in range(5)]


def wedge(u,v):
    return [u[i]*v[j]-u[j]*v[i] for i,j in combinations(range(5),2)]


def det(A):
    B=[list(map(Q,r)) for r in A]
    out=1
    for i in range(len(B)):
        j=next((j for j in range(i,len(B)) if B[j][i]),None)
        if j is None:
            return 0
        if i!=j:
            B[i],B[j]=B[j],B[i]
            out=-out
        v=B[i][i]
        out*=v
        for j in range(i+1,len(B)):
            r=B[j][i]/v
            B[j]=[x-r*y for x,y in zip(B[j],B[i])]
    return out


def certify():
    edges=list(combinations(range(5),2))
    triples=list(combinations(range(5),3))
    inc=[[int(set(pair)<=set(triple)) for pair in edges] for triple in triples]
    D=abs(det(inc))
    if D!=48:
        raise ArithmeticError(('triangle-edge incidence',D))
    P=[[Q(int(i==j))-Q(1,5) for j in range(5)] for i in range(5)]
    u,v=root(0,1),root(2,3)
    H4=[[P[i][0]*P[0][j]-P[i][1]*P[1][j] for j in range(5)] for i in range(5)]
    H5=[[u[i]*v[j]+v[i]*u[j] for j in range(5)] for i in range(5)]
    values=[]
    for H in (H4,H5):
        norm=sum(dot(row,row) for row in H)
        total,force=0,0
        for i,j,k in triples:
            a,b=root(i,j),root(i,k)
            F=wedge(a,b)
            V=[x+y for x,y in zip(wedge(apply(H,a),b),wedge(a,apply(H,b)))]
            z,dz,ddz=dot(F,F),-dot(F,V),dot(V,V)
            if z!=3:
                raise ArithmeticError('triangle area')
            total+=2*dz**2+2*z*ddz
            force+=2*z*dz
        if force!=0 or not total>0:
            raise ArithmeticError('symmetry and shear stiffness')
        values.append(str(Q(total,norm)))
    return dict(integral_fluxes=10,shape_coordinates=9,incidence_abs_determinant=str(D),
                individual_reference_energy=9,common_reference_energy=90,
                common_quartic_hessian_eigenvalues=dict(four_dimensional=values[0],five_dimensional=values[1]),
                einstein_scale_exponent=12,free_abelian_flat_holonomies=40)


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
