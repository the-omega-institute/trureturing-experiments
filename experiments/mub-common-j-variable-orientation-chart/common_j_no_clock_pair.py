#!/usr/bin/env python3
# Exact common-J but no diagonal order-three physical clock pair in C6.
# Coefficients in Q(sqrt2,sqrt3,sqrt7,i), basis monomials indexed 4-bit mask.
from itertools import combinations
P=(2,3,7,-1)
def basis(mask=0,k=1):
    a=[0]*16;a[mask]=k;return tuple(a)
O=basis(k=0);ONE=basis()
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def mul(a,b):
    c=[0]*16
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b):
            if not y:continue
            t=x*y
            for k,p in enumerate(P):
                if ((i&j)>>k)&1:t*=p
            c[i^j]+=t
    return tuple(c)
def scale(a,n):return tuple(x*n for x in a)
def conj(a):return tuple(-x if j&8 else x for j,x in enumerate(a))
def qs(q,r):
    a,b,c,d=q;e,f,g,h=r
    return (add(add(mul(a,e),neg(mul(b,f))),neg(add(mul(c,g),mul(d,h)))),
            add(add(mul(a,f),mul(b,e)),add(mul(c,h),neg(mul(d,g)))),
            add(add(mul(a,g),mul(c,e)),add(mul(d,f),neg(mul(b,h)))),
            add(add(mul(a,h),mul(d,e)),add(mul(b,g),neg(mul(c,f)))))
def comp(q):
    a,b,c,d=q
    return add(a,mul(b,basis(8))),add(c,mul(d,basis(8)))
# q_i raw = N_i + t_i - K; t=(0,1,-1).
q=[(ONE,O,O,neg(ONE)),(add(basis(1),ONE),O,O,neg(ONE)),(add(basis(1),neg(ONE)),O,O,neg(ONE))]
# r_j raw = M_j - braw_j I; braw=(K,sqrt3 I-2K,sqrt3 I+2K).
r=[(ONE,O,neg(ONE),O),(add(basis(4),basis(2)),O,basis(k=2),O),(add(basis(4),basis(2)),O,basis(k=-2),O)]
# 2 omega^k, constant omitted scalar 2.
w=[(basis(k=2),O,O,O),(neg(ONE),basis(2),O,O),(neg(ONE),neg(basis(2)),O,O)]
H=[[None]*6 for _ in range(6)]
for i in range(3):
    for j in range(3):
        a,b=comp(qs(qs(q[i],w[(i*j)%3]),r[j]))
        H[2*i][2*j]=a;H[2*i][2*j+1]=b
        H[2*i+1][2*j]=neg(conj(b));H[2*i+1][2*j+1]=conj(a)
        assert mul(a,conj(a))==mul(b,conj(b))!=O
# Quaternion Hadamard argument establishes unitarity after omitted
# positive row/column normalization of q,r and Fourier sqrt3. Raw
# physical Q blocks have nonzero equal component norms in each block.
def cube(a):return mul(mul(a,a),a)
C=[[cube(x) for x in row] for row in H]
def witness(M,i,j):
    for r in range(1,6):
        v=add(mul(M[r][i],M[0][j]),neg(mul(M[r][j],M[0][i])))
        if v!=O:return r,v
    return None
for label,M in (("column",C),("row",list(zip(*C)))):
    count=0
    for i,j in combinations(range(6),2):
        w0=witness(M,i,j);assert w0 is not None,(label,i,j)
        count+=1;print(label,i,j,"witness",w0[0],w0[1])
    print(label,"all",count,"pairs have unequal coordinate ratio cubes")
print("all 9 balanced Q blocks, all 30 pair obstructions exact")
