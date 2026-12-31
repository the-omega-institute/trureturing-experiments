from fractions import Fraction as F
from itertools import product

def qadd(a,b): return tuple(x+y for x,y in zip(a,b))
def qscale(a,s): return tuple(x*s for x in a)
def qcon(a): return (a[0],-a[1],-a[2],-a[3])
def qmul(a,b):
    w,x,y,z=a; W,X,Y,Z=b
    return (w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W)
def qsum(xs):
    v=(0,0,0,0)
    for x in xs:v=qadd(v,x)
    return v
zero=(0,0,0,0); one=(1,0,0,0)
# Complexified quaternion coefficient is a pair of quaternion real and
# commuting complex-imaginary components. No numerical roots evaluated.
def cmul(a,b):
    A,AI=a;B,BI=b
    return (qadd(qmul(A,B),qscale(qmul(AI,BI),-1)),qadd(qmul(A,BI),qmul(AI,B)))
def cadd(a,b):return (qadd(a[0],b[0]),qadd(a[1],b[1]))
def cscale(a,n):return (qscale(a[0],n),qscale(a[1],n))
def cconq(a):return tuple(qcon(x) for x in a)
# Scale each entry by 2D: coefficient at z^(sign*m*k)
# is D - sign*I*u, where u is axis numerator and I commutes.
def polycoef(axis,sign,D):
    return ((D,0,0,0),qscale(axis,-sign))
def axis(k,n,D):
    k=min(k,(-k)%n)
    # All have norm D exactly. Rotate among distinct rational axes.
    if k%4==0:return (0,D,0,0)
    if k%4==1:return (0,0,D,0)
    if k%4==2:return (0,3*D//5,4*D//5,0)
    return (0,0,0,-D)
def geom(n,e):
    # Sum over m in Z/n of exp(2pi*i*e*m/n), exact by primitive-root relation.
    return n if e%n==0 else 0

controls={'gram':0,'fourier_terms':0,'opposite_pairs':0,'self_inverse':0,'order4_left':0,'order4_right':0,'order4_unit':0,'order4_comm':0,'phase_cross':0}
D=5
for n in range(5,121):
    for k,l in product(range(n),repeat=2):
        total=(zero,zero)
        for s,t in product((-1,1),repeat=2):
            # H^*H; quaternion conjugation acts on coefficient q only.
            coefficient=cmul(cconq(polycoef(axis(k,n,D),s,D)),polycoef(axis(l,n,D),t,D))
            total=cadd(total,cscale(coefficient,geom(n,s*k+t*l)))
            controls['fourier_terms']+=1
        expected=((4*D*D*n if k==l else 0,0,0,0),zero)
        assert total==expected,(n,k,l,total,expected)
        controls['gram']+=1
        if k!=l and (k+l)%n==0:controls['opposite_pairs']+=1
        if k==l and 2*k%n==0:controls['self_inverse']+=1

I=(0,1,0,0)
def special(r):
    a=I; b=((1-r*r)/(1+r*r),0,2*r/(1+r*r),0)
    ab=qmul(a,b)
    x=qscale(qsum([one,a,b,qscale(ab,-1)]),F(-1,2))
    z=qscale(qsum([one,a,qscale(b,-1),ab]),F(-1,2))
    y=qscale(qsum([one,qscale(a,-1),b,ab]),F(-1,2))
    w=qscale(qsum([one,qscale(a,-1),qscale(b,-1),qscale(ab,-1)]),F(-1,2))
    return [[one]*4,[one,qscale(one,-1),b,qscale(b,-1)],[one,a,x,z],[one,qscale(a,-1),y,w]]
def cross(A,r,s,k,l):
    return qmul(qmul(qmul(A[r][k],qcon(A[s][k])),A[s][l]),qcon(A[r][l]))[0]
for m in range(1,121):
    H=special(F(m,121))
    for r,k in product(range(4),repeat=2):
        assert qmul(H[r][k],qcon(H[r][k]))==one;controls['order4_unit']+=1
        L=qsum(qmul(H[r][i],qcon(H[k][i])) for i in range(4))
        R=qsum(qmul(qcon(H[i][r]),H[i][k]) for i in range(4))
        expected=qscale(one,4 if r==k else 0)
        assert L==expected;controls['order4_left']+=1
        assert R==expected;controls['order4_right']+=1
    assert qmul(H[2][1],H[1][2])!=qmul(H[1][2],H[2][1]);controls['order4_comm']+=1
    # Independent rational unit phases (left and right noncommuting), plus row and column permutations.
    a=[(F(3,5),F(4,5),0,0),(0,0,1,0),one,(0,0,0,1)]
    b=[(0,0,0,1),one,(F(5,13),0,F(12,13),0),(0,1,0,0)]
    p=[2,0,3,1]; s=[3,1,0,2]
    G=[[qmul(qmul(a[r],H[p[r]][s[k]]),b[k]) for k in range(4)] for r in range(4)]
    for u,v,k,l in product(range(4),repeat=4):
        assert cross(G,u,v,k,l)==cross(H,p[u],p[v],s[k],s[l])
        controls['phase_cross']+=1
print(controls)
