# One quantum query with a finite zero table

**Finite-height one-query quantum discrimination from the actual positive ordinates.** Use the same first 10,000 entries, radius $3\cdot10^{-9}$, and lexicographic trigram bins as in the [two-prime model](prime-phase-depth.md). At each gate draw a single ordinate independently with replacement from this finite population. Read the base-2 and base-3 clocks on that occurrence to fix the gate. The depth is one or two with equal priors. Give the observer one ordinary application of the resulting unknown four-level channel, any quantum reference, and a joint measurement. Its best success $P_1$ satisfies
$$
0.532092033<P_1<0.532092061.
$$
Supplying an initially maximally entangled four-level probe gives success below $0.53209126$, strictly short of the optimum for these actual weights. Replacing the base-3 reading by a repeat of base 2 gives $P_1=187499/250000=0.749996$: a single $\mathbf i$ input already attains the full-operator benchmark because its three possible signed axes define orthogonal quantum states. For the two distinct primes, two uses of the **same** sampled word on $\operatorname{vec}(T_{i,i})/2$ attain the exact full-operator optimum $21874937/25000000=0.87499748$, verified by comparing all 144 endpoint likelihoods with the nine axis-pair bins. Thus the limiting values $1/2,7/8$ and finite-height values concern fully specified and directly comparable instruments.

**Exact lower and upper certificates.** Let $C=\sum_g(P_{\rm one}(g)-P_{\rm two}(g))|\operatorname{vec}U_g\rangle\langle\operatorname{vec}U_g|$ be the unnormalized Choi matrix difference, with signal index first. The histogram and its convolution yield $C$ with common denominator $16\cdot10^8$ by integer arithmetic. For a trial probe with coefficient matrix $G$, its output difference is $KCK^\dagger/\operatorname{Tr}(G^\dagger G)$, $K=I_4\otimes G$. The real symmetric, rational test matrix $S$ in the certificate satisfies $-I<S<I$, so measuring the two effects $(I\pm S)/2$ proves the lower bound $1/2+\operatorname{Tr}(SKCK^\top)/(4\operatorname{Tr}(G^\top G))$.

For the upper bound the certificate supplies a real rational $Y$ with $Y+C>0,\ Y-C>0,\ uI-\operatorname{Tr}_{\rm signal}Y>0$. For every complex probe factor $G$, conjugation preserves these inequalities, and the positive/negative spectral subspaces give $\|KCK^\dagger\|_1\le \operatorname{Tr}(KYK^\dagger)$. The latter is at most $u\operatorname{Tr}(G^\dagger G)$. Pure probes suffice by purification and a four-dimensional reference suffices by Schmidt decomposition. Therefore $1/2+u/4$ bounds all one-use discrimination protocols. For the maximally entangled case a second rational matrix $B\pm C>0$ gives the specialized upper bound $1/2+\operatorname{Tr}(B)/16$.

The reproducible certificate below takes the uncompressed [Odlyzko table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/) as argument, checks its digest, and certifies both octant indices for every included ordinate using Arb. Every positive-definiteness comparison is checked by all exact rational leading principal determinants. The integer tuples at the end store the upper triangles of symmetric matrices; the code expands them in row order. Continuous numerical optimization was used only to find these rational witnesses.

```python
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from itertools import product
from flint import arb,ctx
import json,sys
"""Recover one fixed bilateral trigram gate from exact projective outputs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt

def canon(q):
    g = gcd(*q)
    sign = 1 if next(x for x in q if x) > 0 else -1
    return tuple(sign*x//g for x in q)

def mul(a, b):
    s,x,y,z=a; t,u,v,w=b
    return s*t-x*u-y*v-z*w,s*u+x*t+y*w-z*v,s*v+y*t+z*u-x*w,s*w+z*t+x*v-y*u

def bar(q):
    a,b,c,d=q
    return a,-b,-c,-d

S=[(1,*v) for v in product((-1,1),repeat=3)]
V=[tuple(int(i==j) for i in range(4)) for j in range(4)]
T=V+S
addresses=list(product(S,repeat=2))
def response(q):
    return [canon(mul(mul(a,q),bar(b))) for a,b in addresses]
def signature(table):
    return sorted(Counter(Counter(table).values()).items())
def fidelity(a,b):
    return Fraction(sum(x*y for x,y in zip(a,b))**2,sum(x*x for x in a)*sum(x*x for x in b))


def choi(hist):
    n=sum(hist.values())
    diff=Counter({g:n*m for g,m in hist.items()})
    for (a,b),u in hist.items():
        for (c,d),v in hist.items():
            diff[canon(mul(a,c)),canon(mul(b,d))]-=u*v
    rows=[[0]*16 for _ in range(16)]
    for (a,b),m in diff.items():
        cols=[mul(mul(a,e),bar(b)) for e in V]
        v=[cols[j][i] for i in range(4) for j in range(4)]
        den=sum(t*t for t in a)*sum(t*t for t in b)
        for i,x in enumerate(v):
            for j,y in enumerate(v):rows[i][j]+=m*x*y*(16//den)
    assert all(sum(rows[4*k+i][4*k+j] for k in range(4))==0 for i,j in product(range(4),repeat=2))
    return {'den':16*n*n,'num':rows}
def finite_histograms(file):
    raw=Path(file).read_bytes();assert sha256(raw).hexdigest()=="3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
    ctx.prec=128;rates=[4*arb(p).log()/arb.pi() for p in (2,3)];h=Counter();j=Counter()
    for row in raw.splitlines()[:10000]:
        g=arb(row.strip().decode(),"0.000000003");bins=[(g*w).floor() for w in rates];assert all(b.is_exact() for b in bins)
        a,b=(S[int(x.unique_fmpz())%8] for x in bins);h[a,b]+=1;j[a,a]+=1
    return h,j

from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json
from flint import fmpq_mat,fmpq

def matrix(rows,den=1):return fmpq_mat([[fmpq(x,den) for x in row] for row in rows])
def identity(n):return fmpq_mat(n,n,[int(i==j) for i,j in product(range(n),repeat=2)])
def check_positive(A):
    m=A.nrows()
    assert A==A.transpose()
    for k in range(1,m+1):
        M=fmpq_mat([[A[i,j] for j in range(k)] for i in range(k)])
        assert M.det()>0
def pt(A):return fmpq_mat([[sum(A[4*k+i,4*k+j] for k in range(4)) for j in range(4)] for i in range(4)])
def kron(G):return fmpq_mat([[G[i%4,j%4] if i//4==j//4 else 0 for j in range(16)] for i in range(16)])
def trace(A):return sum(A[i,i] for i in range(A.nrows()))
def frac(f):return F(int(f.numerator),int(f.denominator))
def check(data,witness):
    c=matrix(data['num'],data['den']);w=witness;h=w['scale'];I=identity(16);I4=identity(4);eps=fmpq(64,h)
    G=matrix(w['G'],h);K=kron(G);S=matrix(w['S'],h)/(1+eps);Y=matrix(w['Y'],h)+eps*I
    check_positive(I-S);check_positive(I+S);check_positive(Y-c);check_positive(Y+c)
    u=fmpq(w['upper'],h);check_positive(u*I4-pt(Y))
    low=F(1,2)+frac(trace(S*K*c*K.transpose())/trace(G*G.transpose()))/4;hi=F(1,2)+frac(u)/4
    B=matrix(w['absC'],h)+eps*I
    check_positive(B-c);check_positive(B+c)
    maxent=F(1,2)+frac(trace(B))/16
    print("optimum bounds",float(low),float(hi),"maximally entangled probe upper",float(maxent))
    assert F('0.532092033')<low<=hi<F('0.532092061')
    assert maxent<F('0.53209126')<low

def expand(upper,n):
    A=[[0]*n for _ in range(n)];seq=iter(upper)
    for i in range(n):
        for j in range(i,n):A[i][j]=A[j][i]=next(seq)
    assert next(seq,None) is None
    return A
w={}
w['scale']=10000000000
w['G']=expand([4980961842, -5554026, 1948832, 15251544, 5024613069, 4246263, 10660985, 4999429433, -16039584, 4994764815],4)
w['S']=expand([-93036108, -43656636, -271875615, 105649565, 150142594, -3607266156, -3498796203, -3224272623, -221280115, -3767257219, -3615345275, -2992671713, -167144675, -3534580884, -2956593402, -2588686591, -580223055, 77774044, 590101022, -2707735848, -120435025, 86850877, 81718835, 7175770056, 13069632, -538566318, -68711166, 6322114240, 80770685, -429220517, -10197360, 514256673, -590761381, 7038923129, -159782299, -44517106, 124062572, -2935571995, 60746342, 129056820, 155594570, 6406330175, 8779467, -39364023, -111364801, 52775217, 6496328798, 269504186, -349080486, -249479941, 6231694625, 174202282, -163902515, -34206239, -4220344374, 236541913, 262684117, -34012558, 568333088, -209943940, 153618366, 128189319, -91690624, -38129679, 56962855, -136134084, -594783371, -294414283, -22137515, 131193233, -3978990427, -875762688, -1169645104, 186695823, -881752769, -475151943, 5674112967, 9351491, -928728431, 5693869143, -1532009071, 2044110299, 2326112959, 182946862, -1922368174, -627259263, -3801957815, -65110550, -3826956608, 2453627058, 6164403250, 1563153737, 457597433, -3808750415, 5805501895, 2125693744, -330179868, -1034675346, -4931572366, -1357432853, -488576079, -215402708, -218370100, -3317865, 592654682, 133283675, -136884970, -32983199, 2855309254, -1351748855, 2298390912, -161402001, 2495972833, -4228071582, 5229819254, -4486429505, -788455913, -388899707, 4948863710, -1040055119, -1980038394, 1842932049, 4287482, -5228118528, -894578795, -1546635536, -50535694, 204975651, 193937027, -269659821, 2102894720, 2116206583, -1940151253, 1646753669, -1112381642, -3512727839],16)
w['Y']=expand([433313190, -875943, -5443618, -4841428, -5924773, -100704097, 61131890, 82872866, -7739473, 40023757, -116403985, 85329296, 3669450, 62082930, 88271556, -169159222, 306974687, 70672181, 101415586, -782470, 9511867, -6620645, -2708166, -6651449, 924903, -35557296, -16013392, 10418254, 6166984, 24902117, 16178529, 296784643, 96010468, 20073748, 24908249, 11064173, 8604429, -3969122, 15140719, -4452590, -11940595, 17672642, -26338177, -10751976, -13494945, 239258400, -9185661, -11673422, -6943437, -13884598, -5659666, 10203239, 24997015, 14894798, 3906081, -19774549, 17247891, 817979, 297988522, -1734465, -2060825, 11678364, 69869405, -7466984, -27789068, 27240831, 96481371, 8435815, -16076980, 18603854, 225691597, -44328336, -74091814, 24717907, -38226043, -24732712, 36178916, -22934922, -58093170, 25746696, -33827197, 388537507, 21722307, 9392029, 148819870, -42177666, 85179254, 7958714, 119301970, 20261927, 25982053, 366735326, -24217154, 110002176, 35961367, 13646850, -31636051, 81823182, 72453345, -56520937, 308377782, 9934498, -16566557, -12229508, 104687340, 10727718, -4277368, -13944197, 383803757, -33251376, 19854524, -5874752, 13765632, 107855485, 26964470, 228383479, -67466768, 7327904, 16874222, -62348044, -43152182, 371767745, 19375101, 73411051, 60388158, -55480460, 244001863, -7324097, 24071002, 5392578, 367211321, 6907533, -47178297, 369975743, -50266001, 305919891],16)
w['upper']=1283682401
w['absC']=expand([431514851, -836335, -5015292, -3614057, -5990295, -100556640, 60328941, 81833366, -7804653, 40394151, -116048013, 85573640, 3690994, 61853785, 88670062, -168374652, 309742382, 71201326, 102599592, -796689, 9146274, -6733482, -2788094, -6711242, 486071, -35504399, -16019908, 10613845, 6904857, 24946173, 16428495, 297538396, 95694270, 20056969, 25120034, 10483048, 8757270, -3995620, 15178225, -4938096, -11896123, 17610512, -26387726, -10032793, -13589990, 239991933, -9225375, -12249330, -6645663, -14125852, -5759116, 10465827, 24373413, 14804538, 3984768, -19406701, 17655668, 874917, 297990045, -1869071, -1757416, 12922275, 69717739, -6941317, -27624388, 27472941, 96090264, 8783984, -15719689, 18719523, 226541332, -43786678, -73105792, 24803814, -37760823, -24955073, 36518118, -23198930, -58044986, 26273501, -34526046, 389658746, 20127002, 9598485, 149414310, -42211510, 85581103, 7962413, 119644693, 20343288, 26445386, 366971919, -23838834, 110045408, 36093363, 13929109, -31536607, 81667675, 72533799, -56363004, 305628774, 9770701, -16478467, -11003400, 103638497, 10846341, -4086155, -13769833, 384920503, -33423138, 21563985, -5891302, 14268742, 108602961, 26500019, 227906225, -68137974, 7085720, 16595596, -62548724, -42426876, 370555981, 19260205, 73760798, 61142536, -55483509, 242438965, -7524770, 23910799, 6058498, 368361961, 7583066, -46381634, 369780919, -51062138, 305056855],16)

def residue(a):
    return canon(mul(mul(a,V[1]),bar(a)))
def grouped_success(hist,mode):
    one=Counter();two=Counter();n=sum(hist.values())
    def label(a,b):
        if mode=='full':return a,b
        if mode=='paired':return residue(a),residue(b)
        return residue(a)
    for (a,b),m in hist.items():
        one[label(a,b)] +=m*n
        for (e,f),k in hist.items():
            two[label(canon(mul(a,e)),canon(mul(b,f)))]+=m*k
    return F(sum(max(one[k],two[k]) for k in one.keys()|two.keys()),2*n*n)
a,b=finite_histograms(sys.argv[1])
check(choi(a),w)
assert grouped_success(a,'full')==grouped_success(a,'paired')==F(21874937,25000000)
assert grouped_success(b,'full')==grouped_success(b,'single')==F(187499,250000)

```
