from fractions import Fraction as Q
from itertools import product
import sympy as S
theta=S.Symbol("theta")
class A:
    def __init__(self,x=0):
        self.d=x if isinstance(x,dict) else {():S.sympify(x)}
    def norm(self): return A({w:S.expand(c) for w,c in self.d.items() if S.expand(c)!=0})
    def __add__(self,b):
        b=b if isinstance(b,A) else A(b)
        d=dict(self.d)
        for w,c in b.d.items(): d[w]=d.get(w,0)+c
        return A(d).norm()
    __radd__=__add__
    def __neg__(self): return A({w:-c for w,c in self.d.items()})
    def __sub__(self,b): return self+-A(b) if not isinstance(b,A) else self+(-b)
    def __rsub__(self,b): return -self+b
    def __mul__(self,b):
        b=b if isinstance(b,A) else A(b)
        d={}
        for u,a in self.d.items():
            for v,c in b.d.items():d[u+v]=d.get(u+v,0)+a*c
        return A(d).norm()
    __rmul__=__mul__
    def __pow__(self,k):
        out=A(1)
        for i in range(k):out=out*self
        return out
def letter(x):return A({(x,):S.Integer(1)})
I=A(1)
unit=['U','V','W']; unitAdj=[x+'*' for x in unit]
U,V,W=map(letter,unit); Ui,Vi,Wi=map(letter,unitAdj)
proj=['R','E','S']+['P'+str(i) for i in range(7)]
R,E,Sv,*Ps=[(I+letter('s'+x))*S.Rational(1,2) for x in proj]
con=['D','B','H','K','C','Z','A']
D,B,H,K,C,Z,Ac=[(2*I+letter('u'+x)+letter('u'+x+'*'))*S.Rational(1,4) for x in con]
J=letter('J'); neg=(I-J)*S.Rational(1,2); pos=(I+J)*S.Rational(1,2)
reader=[]
def eq(a,b):reader.append(a-b)
def comm(a,b):eq(a*b,b*a)
for a,b in [(U,V),(U,E),(V,R),(R,E),(Sv,R),(Sv,E)]:comm(a,b)
eq(Ui*D*U,D+theta*I-H);eq(H,R*H*R)
eq(Vi*B*V,B+theta*I-K);eq(K,E*K*E)
eq(sum(Ps,I*0),I)
for P in Ps:comm(P,C)
digits=sum((P*i for i,P in enumerate(Ps)),I*0)
eq(C*R,theta*R);eq(16*C-digits,Z*S.Rational(1,2))
eq(Ui*C*U,Z*S.Rational(1,2)+theta*Ps[6]);eq(Ac*R,0)
for i,P in enumerate(Ps):
    target=V*Sv*Vi if i==1 else Vi*Sv*V if i==2 else Sv
    eq(Ui*Sv*U*P,target*P)
    target=Ac+E*Sv if i==3 else I*0 if i in [4,5,6] else Ac
    eq(Ui*Ac*U*P,target*P)
eq(Ac*Ps[4],E*Ps[4])
rows=[neg*q for q in reader]
for a in [U,V,R,E,Sv,*Ps,D,B,H,K,C,Z,Ac,W]:rows.append(J*a-a*J)
X=W+Wi
rows.append(pos*(X**5-5*X**3+4*X-I))
rows=[q for q in rows if q.d]
# fixed words, prefix-closed; all unitary letters with inverses/selfadjoint involutions
base=set((x,) for x in unit+unitAdj+['s'+x for x in proj]+['u'+x for x in con]+['u'+x+'*' for x in con]+['J'])
words={()}|base
for q in rows:
    for w in q.d:
        words.update(w[:i] for i in range(1,len(w)+1))
# relation triangles for graph placements and products
tri={((),(),())}
for w in words:
    tri.add((w,(),w));tri.add(((),w,w))
    if len(w)>1:tri.add((w[:-1],w[-1:],w))
for u,v in zip(unit,unitAdj):tri.add(((u,),(v,),()))
for x in con:tri.add((('u'+x,),('u'+x+'*',),()))
for x in ['s'+x for x in proj]+['J']:tri.add(((x,),(x,),()))
for tr in tri: assert all(w in words for w in tr)
s=3+6*len(words)+len(tri)
g=1+3*len(words)+len(tri)+len(rows)
L=5*s+10+10*g
print("reader equations",len(reader),"nonzero switched rows",len(rows),"unitary letters",len(base),"word symbols",len(words),"triangles",len(tri),"max word",max(map(len,words)))
print("projection variables",s,"affine rows",g,"binary questions",L,"matrix order",2*L)
# every main row coefficient is rational affine, normalization rational >0
for q in rows:
    for c in q.d.values():
        assert S.Poly(c,theta).degree()<=1
        assert all(x.is_Rational for x in S.Poly(c,theta).all_coeffs())
    bound=sum(abs(c.subs(theta,0))+abs(c.subs(theta,1)) for c in q.d.values())
    assert bound>0
    for val in [0,S.Rational(1,7),S.Rational(65535,65536),1]:
        assert sum(abs(c.subs(theta,val))/bound for c in q.d.values())<=1
print("PASS")
# Literal deterministic fixed curve entry oracle; indices 0..2*L-1, even=yes, odd=no.
from functools import lru_cache
word_list=sorted(words,key=lambda w:(len(w),w)); triangle_list=sorted(tri)
pair_list=[(0,1),(0,2),(1,2)]
graph={}
idx=3
for w in word_list:
    for i,j in pair_list:
        graph[w,i,j]=(idx,idx+1);idx+=2
triangle_index={q:idx+i for i,q in enumerate(triangle_list)}
assert idx+len(triangle_list)==s
def addrow(*ts):
    out={}
    for i,c in ts:
        out[i]=out.get(i,0)+c
    return {i:S.expand(c) for i,c in out.items() if S.expand(c)!=0}
def addscaled(a,b,c=1):
    return addrow(*a.items(),*((i,c*v) for i,v in b.items()))
def T(w,i,j):
    P,_=graph[w,i,j]
    return {P:S.Integer(2),i:S.Integer(-1),j:S.Integer(-1)}
affine=[{-1:-S.Integer(1),0:S.Integer(1),1:S.Integer(1),2:S.Integer(1)}]
for w in word_list:
    for i,j in pair_list:
        P,W=graph[w,i,j]
        # (3T+4D)/5=2W-E
        affine.append({P:S.Integer(6),i:S.Integer(6),j:S.Integer(-2),W:S.Integer(-10)})
for q in triangle_list:
    u,v,w=q
    row=addscaled({-1:S.Integer(1),triangle_index[q]:S.Integer(-3)},T(u,0,1))
    row=addscaled(row,T(v,1,2));row=addscaled(row,T(w,0,2));affine.append(row)
for q in rows:
    row={}
    for w,c in q.d.items():row=addscaled(row,T(w,0,1),c)
    affine.append(row)
assert len(affine)==g
normrows=[]
for row in affine:
    row={i:S.sympify(c) for i,c in row.items()}
    norm=sum(abs(c.subs(theta,0))+abs(c.subs(theta,1)) for c in row.values())
    assert norm>0
    normrows.append({i:S.expand(c/norm) for i,c in row.items()})
# Boolean moment polynomials: key (mask of sign positive indicators, set of yes input variables)
def madd(a,b,scale=Q(1)):
    out=dict(a)
    for k,c in b.items():out[k]=out.get(k,Q(0))+scale*c
    return {k:c for k,c in out.items() if c}
def mmul(a,b):
    out={}
    for (m,f),c in a.items():
        for (n,h),d in b.items():
            k=(m|n,f|h);out[k]=out.get(k,Q(0))+c*d
    return {k:c for k,c in out.items() if c}
ONE={(0,frozenset()):Q(1)}
def smon(j):return {(1<<j,frozenset()):Q(1)}
def fmon(i):return {(0,frozenset([i])):Q(1)}
alpha=Q(1,64*(1+3*s)**2)
@lru_cache(None)
def ordinary(i):
    if i<s:return fmon(i)
    t=i-s
    if t<4:return smon(t)
    if t<10:
        j,k=list((j,k) for j in range(4) for k in range(j+1,4))[t-4]
        return mmul(smon(j),smon(k))
    j,k=divmod(t-10,s)
    return mmul(smon(j),fmon(k))
O=5*s+10
def expval(a):
    out=Q(0)
    for (m,f),c in a.items():
        k=m.bit_count()
        sp=alpha/8 if k==4 else Q(1,2**k)
        out+=sp*Q(1,2**len(f))*c
    return out
@lru_cache(None)
def wpoly(group,value):
    gi,sg=divmod(group,2); eps=1 if sg==0 else -1
    row=normrows[gi];b={}
    for i,c in row.items():
        cf=Q(c.subs(theta,S.Rational(value.numerator,value.denominator)))
        b=madd(b,ONE if i==-1 else fmon(i),cf)
    z=madd({k:2*c for k,c in smon(0).items()},ONE,Q(-1))
    out={}
    for j in range(4):out=madd(out,smon(j),Q(9,4))
    for j in range(4):
        for k in range(j+1,4):out=madd(out,mmul(smon(j),smon(k)),Q(-3,2))
    return madd(out,mmul(z,b),Q(eps,4))
def yes(i,value):
    if i<O:return expval(ordinary(i))
    group,_=divmod(i-O,5)
    return expval(wpoly(group,value))/5
def yy(i,j,value):
    if i==j:return yes(i,value)
    if j<i:i,j=j,i
    if j<O:return expval(mmul(ordinary(i),ordinary(j)))
    gj,_=divmod(j-O,5); Wj=wpoly(gj,value)
    if i<O:return expval(mmul(ordinary(i),Wj))/5
    gi,_=divmod(i-O,5); Wi=wpoly(gi,value)
    if gi==gj:return (expval(mmul(Wi,Wi))-expval(Wi))/20
    return expval(mmul(Wi,Wj))/25
def entry(i,j,value):
    assert 0<=i<2*L and 0<=j<2*L
    qi,ai=divmod(i,2);qj,aj=divmod(j,2)
    q=yy(qi,qj,value)
    if not ai and not aj:return q
    if not ai and aj:return yes(qi,value)-q
    if ai and not aj:return yes(qj,value)-q
    return 1-yes(qi,value)-yes(qj,value)+q
# Exact sampled literal blocks, including all row types and final index; quadratic interpolation.
samples=[0,1,s-1,s,s+3,s+4,s+9,s+10,O-1,O,O+1,O+4,O+5,O+10,O+10*1426,L-2,L-1]
checks=0
for i,j in product(samples,repeat=2):
    for a,b in product(range(2),repeat=2):
        ii,jj=2*i+a,2*j+b
        vals=[entry(ii,jj,Q(k,3)) for k in range(4)]
        assert all(v>=0 for v in vals)
        assert vals[3]-3*vals[2]+3*vals[1]-vals[0]==0
        assert all(entry(jj,ii,Q(k,3))==v for k,v in enumerate(vals))
        checks+=1
    assert sum(entry(2*i+a,2*j+b,Q(1,7)) for a,b in product(range(2),repeat=2))==1
for i in samples:
    assert entry(2*i,2*i+1,Q(1,7))==0
print("literal quadratic entry oracle panels",checks,"PASS")
