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
