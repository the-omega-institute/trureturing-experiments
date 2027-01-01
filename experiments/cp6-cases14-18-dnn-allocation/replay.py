# Exact CP6 Cases14--18 chart action controls and support masks; no numeric sampling.
import sympy as S
from itertools import combinations
from collections import defaultdict
a,b,c,d,e,f,g=S.symbols("a b c d e f g",real=True)
xs=[a,b,c,d,e,f,g]
zz=S.symbols("za zb zc zd ze zf zg",nonzero=True)
def mon(t):
    t=S.expand(2*t); k=[t.coeff(x) for x in xs]
    assert all(v.is_Integer for v in k) and S.expand(t-sum(v*x for v,x in zip(k,xs)))==0
    return S.prod(z**v for z,v in zip(zz,k))
def exact(expr):
    # represent all angle polynomials in e^{ix/2}; no floating arithmetic
    repl={}
    for p in expr.atoms(S.sin,S.cos):
        v=mon(p.args[0]);w=1/v
        repl[p]=(v+w)/2 if p.func==S.cos else (v-w)/(2*S.I)
    return S.expand(expr.xreplace(repl))
def ck(x,y):
    assert exact(x-y)==0,(x,y,exact(x-y))
mats={
15:[(-1,0),(-1,b),(-1,a),(1,b+c),(1,a+d),(1,b),(1,a),(1,e+f),(-1,f),(1,a+b),(-1,c),(1,c+e),(1,d+e),(-1,d),(-1,e)],
16:[(-1,b),(-1,a),(1,b+c),(1,b+d),(1,a+e),(1,a+b),(-1,c),(-1,d),(1,c+f),(1,e+f),(1,e+g),(-1,e),(1,f-g),(-1,f),(-1,g)],
17:[(-1,b),(-1,a),(1,b+c),(1,b+d),(1,a+e),(1,a+b),(-1,c),(-1,d),(1,c+f),(1,e-f),(1,e+g),(-1,e),(1,f+g),(-1,f),(-1,g)],
18:[(-1,d),(1,d+e),(1,b+c),(-1,c),(-1,c+f),(-1,e),(1,a+e),(1,c+d),(1,c+d+f),(-1,a),(1,a+b),(1,a+b-f),(-1,b),(-1,b-f),(1,f)]}
sups={15:["12","134","135","146","256","356","456"],16:["123","124","125","136","246","346","356"],17:["123","124","125","136","246","356","456"],18:["123","234","345","145","125","346","146","126"]}
sin=S.sin;cos=S.cos
def C(x,T,L):return 2*sin(x)*cos(T/2)*cos(L/2)
def R(x,L,H):return 2*sin(x)*sin(L/2)*sin(H/2)
T=a+b+c+d+e; U=b+c+e+f
# Expected outside-row expressions. A missing entry is deliberately unclassified, allowed.
D15={
"12":{3:0,4:0,5:2*cos(U/2)*cos((b+c-e-f)/2),6:2*sin((f-a-d)/2)*sin((f+a+d)/2)},
"134":{2:0,5:C(b,T,a+b+c-d-e),6:C(a,T,a+b-c+d-e)},
"135":{2:C(b,U,b+c-e-f),4:C(b,T,a+b+c-d-e),6:C(c,T,-a+b+c-d+e)},
"146":{2:R(a,f-a-d,f+a+d),3:C(a,T,a+b-c+d-e),5:C(d,T,a-b-c+d+e)},
"256":{1:-sin(e)+sin(f)*cos(b+c)+sin(e+f)*cos(a+d),3:C(e,U,-b+c+e+f),4:R(e,f-a-d,a-d+f)},
"356":{1:C(c,T,-a+b+c-d+e),2:C(e,U,-b+c+e+f),4:C(e,T,-a-b+c+d+e)},
"456":{1:C(d,T,a-b-c+d+e),2:R(e,f-a-d,a-d+f),3:C(e,T,-a-b+c+d+e)}}
T1=a+b+c+e+f;T2=a+b+d+e+g;L=d+f-c-g;H=d+g-c-f
J125=-sin(b)*cos(g)+sin(d)*cos(a+e)+sin(b+d)*cos(c+f)
J356=-sin(e)*cos(d)+sin(g)*cos(a+b)+sin(e+g)*cos(c+f)
D16={
"123":{4:C(b,T1,a+b+c-e-f),5:C(b,T2,a+b+d-e-g),6:C(a,T1,a+b-c+e-f)},
"124":{3:C(b,T1,a+b+c-e-f),5:R(b,L,H),6:C(c,T1,-a+b+c-e+f)},
"125":{3:C(b,T2,a+b+d-e-g),4:R(b,L,H),6:J125},
"136":{2:C(a,T1,a+b-c+e-f),4:C(e,T1,a-b-c+e+f),5:C(e,T2,a-b-d+e+g)},
"246":{1:C(c,T1,-a+b+c-e+f),3:C(f,T1,-a-b+c+e+f),5:R(f,H,c+d+f-g)},
"346":{1:C(e,T1,a-b-c+e+f),2:C(f,T1,-a-b+c+e+f),5:0},
"356":{1:C(e,T2,a-b-d+e+g),2:J356,4:0}}
T3=a+b+c+e-f;K=d-c-f-g
D17={
"123":{4:C(b,T3,a+b+c-e+f),5:C(b,T2,a+b+d-e-g),6:C(a,T1,a+b-c+e-f)},
"124":{3:C(b,T3,a+b+c-e+f),5:R(b,K,d-c+f+g),6:C(c,T1,-a+b+c-e+f)},
"125":{3:C(b,T2,a+b+d-e-g),4:R(b,K,d-c+f+g),6:J125},
"136":{2:C(a,T1,a+b-c+e-f),4:C(e,T3,-a+b+c-e+f),5:C(e,T2,a-b-d+e+g)},
"246":{1:C(c,T1,-a+b+c-e+f),3:C(f,a+b+c+f-e,a+b-c-f+e),5:R(f,K,c+d+f+g)},
"356":{1:C(e,T2,a-b-d+e+g),2:J356,4:0},
"456":{2:R(f,K,c+d+f+g),3:0}}
# Verify J125 and J356 exact lower rewrites for Cases16/17.
ck(J125-sin(b+d)*(cos(c+f)-cos(d+g)),sin(d)*(cos(a+e)+cos(b+d+g)))
ck(J356-sin(e+g)*(cos(c+f)-cos(d+g)),sin(g)*(cos(a+b)+cos(e+d+g)))
D18={
"123":{4:C(e,T,a-b-c+d+e),5:C(d,T,-a-b+c+d+e),6:C(d,T,-a-b+c+d+e+2*f)},
"234":{1:C(e,T,a-b-c+d+e),5:C(a,T,a+b-c-d+e),6:C(a,T,a+b-c-d+e-2*f)},
"345":{1:C(b,T,a+b+c-d-e),2:C(a,T,a+b-c-d+e),6:0},
"145":{2:C(c,T,-a+b+c+d-e),3:C(b,T,a+b+c-d-e),6:0},
"125":{3:C(d,T,-a-b+c+d+e),4:C(c,T,-a+b+c+d-e),6:0},
"346":{1:C(b-f,T,a+b+c-d-e),2:C(a,T,a+b-c-d+e-2*f),5:0},
"146":{2:C(c+f,T,-a+b+c+d-e),3:C(b-f,T,a+b+c-d-e),5:0},
"126":{3:C(d,T,-a-b+c+d+e+2*f),4:C(c+f,T,-a+b+c+d-e),5:0}}
expected={15:D15,16:D16,17:D17,18:D18}
# Superset of possible zero outside rows. Strictly positive entries proven in prose.
maybe={15:{'12':'3456','134':'2','135':'2','146':'2','256':'34','356':'2','456':'2'},
16:{'123':'5','124':'5','125':'34','136':'5','246':'','346':'5','356':'14'},
17:{'123':'','124':'','125':'','136':'','246':'','356':'4','456':'13'},
18:{'123':'','234':'','345':'6','145':'6','125':'6','346':'5','146':'5','126':'5'}}
masks={14:["1234","1245","2456","136","356"],15:["1234","1235","1246","2356","2456"],16:["1235","1245","1356","3456","246"],17:["123","124","125","136","246","3456"],18:["123","234","3456","1456","1256"]}
def maximal(ss): return {i for i in ss if not any(i<j for j in ss)}
count=0
for n,panel in mats.items():
    M=S.eye(6);ph={}
    for (i,j),(sign,t) in zip(combinations(range(6),2),panel):
        M[i,j]=M[j,i]=sign*S.cos(t);ph[i,j]=ph[j,i]=t if sign==-1 else S.pi-t
    for st in sups[n]:
        I=[int(x)-1 for x in st];v=S.zeros(6,1)
        if len(I)==2:
            for i in I:v[i]=1
        else:
            for i in I:
                j,k=set(I)-{i};v[i]=S.sin(ph[j,k])
        for i in I:ck((M*v)[i],S.Integer(0));count+=1
        for i,y in expected[n][st].items():ck((M*v)[i-1],S.sympify(y));count+=1
    cand=[]
    for k in range(1,len(sups[n])+1):
        for group in combinations(sups[n],k):
            if all(set(y)-set(x)<=set(maybe[n][x]) and set(x)-set(y)<=set(maybe[n][y]) for x,y in combinations(group,2)):
                cand.append(frozenset().union(*map(frozenset,group)))
    got=maximal(cand)
    assert got==set(map(frozenset,masks[n])),(n,got)
    print(n,sorted(''.join(sorted(x)) for x in got))
# Case14 actual graph induced sign rank1 PSD singular iff complete bipartite nonempty parts.
neg={frozenset(x) for x in ["12","13","14","25","45","36","56"]}
zsets=[]
for k in range(2,7):
    for st in combinations("123456",k):
        I=set(st)
        for j in range(1,k):
            for s in combinations(st,j):
                Ls=set(s);Rs=I-Ls
                if all((frozenset([x,y]) in neg)==((x in Ls)!=(y in Ls)) for x,y in combinations(st,2)):
                    zsets.append(frozenset(I))
got=maximal(zsets)
assert got==set(map(frozenset,masks[14]))
print(14,sorted(''.join(sorted(x)) for x in got))
print("PASS",count,"literal zero/action identities and all maximal clique/support masks")
