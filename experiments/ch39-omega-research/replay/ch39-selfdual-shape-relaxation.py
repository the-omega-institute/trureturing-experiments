"""Check exactly the linearized Hodge map from nine shape coordinates to the SD/ASD block."""
from fractions import Fraction
from itertools import combinations
import json

def determinant(A):
    m=[[Fraction(v) for v in row] for row in A]
    result=1
    for j in range(len(m)):
        pivot=next((i for i in range(j,len(m)) if m[i][j]),None)
        if pivot is None:
            return 0
        if pivot!=j:
            m[j],m[pivot]=m[pivot],m[j]
            result=-result
        a=m[j][j]
        result*=a
        for i in range(j+1,len(m)):
            ratio=m[i][j]/a
            m[i]=[x-ratio*y for x,y in zip(m[i],m[j])]
    return result

def certify():
    pairs=list(combinations(range(4),2))
    bases=[]
    for i in range(3):
        H=[[0]*4 for _ in range(4)]
        H[i][i],H[3][3]=1,-1
        bases.append(H)
    for i,j in pairs:
        H=[[0]*4 for _ in range(4)]
        H[i][j]=H[j][i]=1
        bases.append(H)
    columns=[]
    for H in bases:
        coeff=[]
        for j,sign in enumerate((1,-1,1)):
            F=[[0]*4 for _ in range(4)]
            for (a,b),value in ((pairs[j],1),(pairs[5-j],sign)):
                F[a][b],F[b][a]=value,-value
            G=[sum(H[a][k]*F[k][b]+H[b][k]*F[a][k] for k in range(4)) for a,b in pairs]
            if any(G[5-i]!=-s*G[i] for i,s in enumerate((1,-1,1))):
                raise ArithmeticError('image must be anti-self-dual')
            coeff.extend(G[:3])
        columns.append(coeff)
    det=determinant(columns)
    if not det:
        raise ArithmeticError('a shear is invisible to the Hodge star')
    return dict(trace_free_shears=len(columns),sd_asd_coordinates=len(columns[0]),
                absolute_determinant_for_induced_two_form_map=str(abs(det)),
                rank=9,negative_complex_cokernel_dimension_under_irreducibility=0)

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
