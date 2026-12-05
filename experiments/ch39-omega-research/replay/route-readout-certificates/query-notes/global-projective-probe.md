# Sharp angular resolution of a projective probe

**Sharp angular resolution for one projective probe of all 64 bilateral trigram gates.** Fix a calibrated full quaternion-line readout and allow the input projective line $q$ to range over real nonzero quaternions. Each of the 64 labels $a,b\in S$ acts as $G_{a,b}(q)=aqb^{-1}$. The projective angle between unit representatives is $\arccos|\langle u,v\rangle|$. Equal outputs for two distinct labels have separation zero. The largest possible minimum separation over the 2016 pairs is
$$
\Delta_*=\arccos\frac{18+\sqrt5}{22}=23.100032948\ldots^\circ .
$$
One optimizer is
$$
q_*=[22:1+3\sqrt5:7-\sqrt5:0].
$$
Over rational quaternion lines $\Delta_*$ is the supremum; every rational input has strictly smaller separation. A nearest-line decoder at a known input tolerates an arbitrary angular readout error strictly below half of its actual minimum separation. At equality a midpoint of a closest pair can arise from both labels. In particular the optimal real-input threshold is $11.550016474\ldots^\circ$. This measures observed endpoint precision in the Octarcon model.

**Reduction to rotations.** Let $T=A_4$ be the projective tetrahedral rotations represented by the coordinate units and the eight trigrams, $V=\{1,i,j,k\}$, and $S=T\setminus V$. Every $k\in T$ occurs as $a^{-1}a'$ with $a,a'\in S$: in the three-element quotient choose a nonzero residue for $a$ such that that of $ak$ is also nonzero. The left and right factors can be chosen independently. Thus the squared fidelity of the closest addressed pair is the square of
$$
F(q)=\max_{(u,v)\in T^2\setminus\{(1,1)\}} |\langle u,qv q^{-1}\rangle|
$$
using unit representatives of $u,v$. This follows by bi-invariance of the quaternion inner product. Write $R$ for the three-dimensional rotation induced by conjugation with $q$. The possibilities are a constant $1/2$, the maximum absolute rotation entry, half the largest absolute row or column sum, and
$$
(1+\max_{\epsilon,\delta\in\{\pm1\}^3}\epsilon^\top R\delta)/4 .
$$
Here the absolute row sum means the sum of the absolute entries of that row. The four terms come respectively from the real axis against a trigram, two pure axes, a pure axis against a trigram, and two trigrams. The maximum includes every address collision.

Interchanging the two input and output labels under quaternion inversion preserves all their projective distances. Independent left and right proper signed permutations of $R$ preserve $F$, as does transposition. Choose the cube rotation closest to $R$ in projective quaternion angle and multiply by its inverse. The identity is now a closest cube rotation. Write the resulting line as $[1:x:y:z]$: the scalar coordinate of a closest representative is nonzero because the four coordinate units already span the real quaternions. Conjugation by a cube rotation permutes and changes the signs of the vector components; inversion supplies the opposite sign when required. We may therefore take $x\ge y\ge z\ge0$. Comparing with cube representatives $[1:1:0:0]$ and $[1:1:1:1]$ gives $x\le\sqrt2-1,\ x+y+z\le1$. These restrictions cover every input up to symmetries. Every symmetry used here maps rational projective lines to rational projective lines.

**Lower bound on the largest pairwise overlap.** Put $N=1+x^2+y^2+z^2$ and $t=(18+\sqrt5)/22$. Three terms in the maximum give $F(q)N\ge\max(U,V_0,W)$, where
$$
U=1+x^2-y^2-z^2,\quad V_0=1+xy+xz+yz,\quad
W=(1+(x-y)^2+2(x+y)-z^2)/2 .
$$
They use $R_{11}$ and the two diagonal sign pairs $((1,1,1),(1,1,1))$, $((1,-1,-1),(1,-1,1))$. At $x_*=(1+3\sqrt5)/22,\ y_*=(7-\sqrt5)/22,\ z_*=0$, all three numerators equal $tN$. Exact substitution into the remaining signed correlations gives $F(q_*)=t$.

To verify the bound throughout the chamber, the stand-alone certificate below bisects the cube $[0,1/2]^3$. It discards 686 subboxes wholly outside the chamber, proves $F\ge919822/10^6>t$ in 3775 subboxes, and leaves 55 subboxes strictly within sup-distance $1/1000$ of $(x_*,y_*,0)$. Each lower bound uses interval endpoints in $U,V_0,W$, the upper bound on $N$, and $x-y\ge0$. The local proof treats $P_1=U-tN,P_2=V_0-tN,P_3=W-tN$. They vanish at the optimizer. If $s>0$ is the sup-distance of a nearby point, divide its displacement by $s$; the resulting unit direction has nonnegative third component. On the five unit faces the certificate checks by outward-rounded rational interval arithmetic that some $\nabla P_j$ has directional derivative **at least $1531/8000$**. Each quadratic remainder is bounded in absolute value by $6s^2$, so for $s<1/1000$ some $P_j>0$. This also proves uniqueness in the chosen chamber. The optimizer has an irrational projective coordinate, and rational points approach it by density. No floating-point comparison enters the global or local bounds. Run the following Python 3 program without additional packages.

```python
"""Certify the optimum over all projective input lines for the 64 bilateral gates.
All enclosure tests below use only integer arithmetic.
"""
from collections import Counter
from itertools import product

# Chart coordinates are measured in units 1/D. T is a strict rational
# upper bound on (18+sqrt(5))/22, used only away from the optimizing ball.
D=2**24
T=919822
den=10**6
counts=Counter()

def cover(x,y,z,h):
    if y>x+h or z>y+h or x+y+z>D or (D+x)**2>2*D*D:
        counts["outside"]+=1
        return
    # Entire box lies at sup-distance < 1/1000 from the algebraic optimizer.
    if (3495*D <= 10000*x <= 10000*(x+h) <= 3512*D and
        2157*D <= 10000*y <= 10000*(y+h) <= 2174*D and
        10000*(z+h)<=9*D):
        counts["local"]+=1
        return
    hi=x+h,y+h,z+h
    norm=D*D+sum(i*i for i in hi)
    # Lower bounds for the axis pair and two body-diagonal pairs.
    u=D*D+x*x-hi[1]**2-hi[2]**2
    v=D*D+x*y+x*z+y*z
    # x>=y on the admitted chamber; |x-y|>=max(0,x-(y+h))
    tw=D*D+max(0,x-hi[1])**2 + 2*D*(x+y)-hi[2]**2
    if den*max(2*u,2*v,tw)>=2*T*norm:
        counts["bounded"]+=1
        return
    assert h%2==0,(x/D,y/D,z/D,h/D)
    s=h//2
    for a,b,c in product((0,s),repeat=3):
        cover(x+a,y+b,z+c,s)

cover(0,0,0,D//2)
print("global cover:",dict(counts))

# Rationals plus sqrt(5), used only for the optimizer and exact derivatives.
from fractions import Fraction as Q
class K:
    def __init__(self,a=0,b=0): self.a,self.b=Q(a),Q(b)
    def __add__(self,v):
        if not isinstance(v,K):v=K(v)
        return K(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return K(-self.a,-self.b)
    def __sub__(self,v):return self+-v
    def __rsub__(self,v):return -self+v
    def __mul__(self,v):
        if not isinstance(v,K):v=K(v)
        return K(self.a*v.a+5*self.b*v.b,self.b*v.a+self.a*v.b)
    __rmul__=__mul__
    def bounds(self):
        pairs=[self.a+self.b*Q(i,10**9) for i in (2236067977,2236067978)]
        return min(pairs),max(pairs)
    def zero(self):return self.a==self.b==0
assert 2236067977**2<5*10**18<2236067978**2
x,y,t=K(Q(1,22),Q(3,22)),K(Q(7,22),Q(-1,22)),K(Q(18,22),Q(1,22))
assert t.bounds()[1]<Q(T,den)
for value,lo,hi in ((x,Q(3503,10000),Q(3505,10000)),(y,Q(2165,10000),Q(2166,10000))):
    assert lo<value.bounds()[0] and value.bounds()[1]<hi
n=1+x*x+y*y
active=[1+x*x-y*y,1+x*y,(1+(x-y)*(x-y)+2*(x+y))*Q(1,2)]
assert all((v-t*n).zero() for v in active)
g=((2*(1-t)*x,-2*(1+t)*y,K()),
   (y-2*t*x,x-2*t*y,x+y),
   (1+x-y-2*t*x,1+y-x-2*t*y,K()))
# Round the exact algebraic coefficients outwards to thousandths.
def ceil(v):return -((-v.numerator)//v.denominator)
def enclose(v):
    a,b=v.bounds();return ((1000*a).__floor__(),ceil(1000*b))
grad=[[enclose(c) for c in row] for row in g]
def product_lower(a,b):return min(i*j for i,j in product(a,b))
def dir_lower(box):
    return max(sum(product_lower(h,v) for h,v in zip(row,box)) for row in grad)
# For every unit sup-norm displacement with dz>=0, some active numerator
# has directional derivative greater than 1/50. Face mesh denominators are 32.
scale=32;worst=10**8
for i,fixed in ((0,-scale),(0,scale),(1,-scale),(1,scale),(2,scale)):
    domains=[list(range(-scale,scale)),list(range(-scale,scale)),list(range(scale))]
    domains[i]=[fixed]
    for cell in product(*domains):
        bounds=[(v,v if j==i else v+1) for j,v in enumerate(cell)]
        worst=min(worst,dir_lower(bounds))
assert 50*worst>1000*scale
print("local linear margin >=",Q(worst,1000*scale))
# All three quadratic remainders have coefficient absolute-sum <= 6:
# P1: 1-t, -(1+t), -(1+t).
# P2: -t three times, +1 three times.
# P3: 1/2-t twice, -1/2-t once, -1 for xy.
assert 6*Q(1,1000)<Q(1,50)
# Check every remaining candidate correlation at the proposed optimizer.
m=((1+x*x-y*y,2*x*y,2*y),(2*x*y,1-x*x+y*y,-2*x),(-2*y,2*x,1-x*x-y*y))
def leq(v,b):
    d=b-v
    return d.zero() or d.bounds()[0]>0
signed=tuple(product((-1,1),repeat=3))
for row in m:
    for v in row:
        assert leq(v,t*n) and leq(-v,t*n)
for row in (*m,*zip(*m)):
    for ss in signed:assert leq(sum(a*b for a,b in zip(ss,row)),2*t*n)
for b,c in product(signed,repeat=2):
    h=sum(b[i]*c[j]*m[i][j] for i in range(3) for j in range(3))
    assert leq(n+h,4*t*n)
print("all quaternion correlations attain the stated upper bound")

```

**An executable rational benchmark near the sharp bound.** Requiring the largest pairwise absolute overlap to be at most (23/25), the least squared norm of a primitive integral input representative is **2105**. Up to arbitrary coordinate permutations and signs the only minimizer is ([30:30:17:4]), of overlap (3873/4210). As in the address proof, the primitive norm measures the direction. The integer register may be scaled to execute all gates. For enumeration, projective inversion together with cube conjugations generates all signed permutations of the three imaginary components, and global sign is identified. Left multiplication by (i) exchanges the scalar and first imaginary coordinate up to signs and permutation of the other two. These symmetries generate arbitrary signed coordinate permutations in four coordinates. Consequently it suffices to enumerate primitive ((w,x,y,z)) sorted nonnegative. The code first takes the crude upper bound 4210 from ((60,21,13,0)) and tests every candidate of smaller or equal norm, shrinking the bound as it finds witnesses. All comparisons are integral.

```python
from itertools import product
from math import gcd,isqrt
from fractions import Fraction

def worst_overlap(w,x,y,z):
    n=w*w+x*x+y*y+z*z
    M=((n-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)),(2*(x*y+w*z),n-2*(x*x+z*z),2*(y*z-w*x)),(2*(x*z-w*y),2*(y*z+w*x),n-2*(x*x+y*y)))
    num=max(4*abs(c) for row in M for c in row)
    num=max(num,2*max(sum(abs(c) for c in row) for row in (*M,*zip(*M))))
    for u,v in product((-1,1),repeat=2):
        num=max(num,n+sum(abs(a+u*b+v*c) for a,b,c in M))
    return num,4*n

# Positive sorted entries suffice by cube left multiplication, conjugation,
# and inversion. Their actions generate all coordinate permutations/signs.
cap=4210
best=None;witnesses=[]
for w in range(1,isqrt(cap)+1):
    for x in range(min(w,isqrt(cap-w*w))+1):
        n0=w*w+x*x
        for y in range(min(x,isqrt(cap-n0))+1):
            for z in range(min(y,isqrt(cap-n0-y*y))+1):
                n=n0+y*y+z*z
                if best is not None and n>best or gcd(w,x,y,z)!=1:continue
                j,k=worst_overlap(w,x,y,z)
                if 25*j>23*k:continue
                if n!=best:best=n;witnesses=[]
                witnesses.append(((w,x,y,z),Fraction(j,k)))
print(best,witnesses)

```
