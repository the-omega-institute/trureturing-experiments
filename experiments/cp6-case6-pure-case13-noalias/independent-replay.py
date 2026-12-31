from fractions import Fraction as F
from itertools import product, combinations, permutations
import sympy as s

def trig(t): return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def mul(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def neg(a): return a[0],-a[1]
def m(*a):
 v=(F(1),F(0))
 for x in a:v=mul(v,x)
 return v
def si(a):return a[1]
def co(a):return a[0]
def qr(v):return s.Rational(v.numerator,v.denominator)
def matrows(v):return s.Matrix([[qr(x) if isinstance(x,F) else x for x in r] for r in v])

panels=0; zero=0; norms=0
vals=[F(1,7),F(1,5),F(1,3)]
for ta,tb,tc,te,td in product(vals,vals,vals,vals,[F(1,4),F(1,2),F(1),F(2),F(3)]):
 a,b,c,e,d=map(trig,[ta,tb,tc,te,td])
 # a+b+c+e etc small; d<pi: the two sine signs identify literal inequalities.
 if si(m(d,neg(a),neg(c),neg(e)))<=0 or si(m(b,d,e))<=0:continue
 T=m(a,b,c)
 assert si(T)>0
 L4=(si(m(a,c))-si(b))/si(T)
 L5=(si(m(b,c))-si(a))/si(T)
 assert L4*si(m(b,c))+L5*si(b)==si(c)
 assert L4*si(a)+L5*si(m(a,c))==si(c)
 w=(si(d)-L4*si(m(b,d)))/si(b)
 z=(si(m(a,e))-L5*si(e))/si(a)
 assert w>z
 assert si(m(b,c))*si(m(a,c))-si(a)*si(b)==si(c)*si(T)>0
 S=matrows([[1,-1,-1,co(b),co(a),co(e)],[-1,1,1,-co(b),co(m(b,c)),co(m(b,d))],[-1,1,1,co(m(a,c)),-co(a),-co(e)],[co(b),-co(b),co(m(a,c)),1,-co(c),-co(d)],[co(a),co(m(b,c)),-co(a),-co(c),1,co(m(a,e))],[co(e),co(m(b,d)),-co(e),-co(d),co(m(a,e)),1]])
 rr=[(1,1,0,0,0,0),(1,0,1,0,0,0),(0,si(c),0,si(m(b,c)),si(b),0),(0,0,si(c),si(a),si(m(a,c)),0),(0,si(d),0,si(m(b,d)),0,si(b)),(0,0,si(m(a,e)),0,si(e),si(a))]
 V=matrows(rr).T
 assert V.det()!=0
 for col in range(6):
  v=V[:,col]; Sv=S*v
  assert (v.T*Sv)[0]==0 and all(x>=0 for x in Sv)
  ind=[i for i in range(6) if v[i]>0]
  P=S.extract(ind,ind)
  assert P.rank()==(1 if col<2 else 2)
  assert all(P.extract(J,J).det()>=0 for t in range(1,len(ind)+1) for J in combinations(range(len(ind)),t))
  zero+=1
 panels+=1
print('independent broad Case6 panels',panels,'literal zero/PSD support checks',zero)
# General rational coefficient identities, not sample angles.
x,y,M,X,Y,w,h,z,l,u,v,D4,D5,L=s.symbols('x y M X Y w h z l u v D4 D5 L')
p=X*x-w*h;q=Y*y-z*l;D=p*q-u*v*x*y
N4=u*((D4*x-h*h)*q-v*L*x*y);N5=v*((D5*y-l*l)*p-u*L*x*y)
C=L*q-v*(D5*y-l*l);B=L*p-u*(D4*x-h*h)
assert s.expand(N4+q*B-L*D)==0 and s.expand(p*C+N5-L*D)==0
assert s.expand(N4-p*C-N5+q*B)==0
print('independent symbolic normalization identities',3)

# Case13: every noalias adjacency forest at exact all-tied theta=pi.
I=s.I;Z=s.symbols('z',nonzero=True);Q=s.Rational
def unit(t):return (1-t*t+2*t*I)/(1+t*t)
def prodc(ls):return s.expand(s.prod(ls))
a0=unit(Q(1,5));a1=unit(Q(1,6));a2=s.expand(s.simplify(I/(a0*a1)),complex=True)
ang=[a0,a1,a2,a0,a1,a2]
assert prodc(ang)==-1
phase=[prodc(ang[:j]) for j in range(6)]
V=s.zeros(6);Vtw=s.zeros(6)
for j in range(6):
 for delta,v in [(-1,s.im(ang[j])),(0,s.im(prodc([ang[j-1],ang[j]]))),(1,s.im(ang[j-1]))]:
  i=(j+delta)%6;V[i,j]=v;Vtw[i,j]=v*Z**((i-j-delta)//6)
assert V.det()!=0
w=s.Matrix([(-1)**i*phase[i] for i in range(6)])
masks=0; factors=0; entries=0; gauges=0; kernels=0
for choices in product(range(3),repeat=3):
 E=sorted([j+3*(c-1) for j,c in enumerate(choices) if c])
 active=set(E)|{(j+1)%6 for j in E}
 Ccols=[];phys=[];cent=[]
 for j in E:
  c=s.zeros(6,1);c[j]=j+1;c[(j+1)%6]=2;Ccols.append(c)
  span={i%6:i for i in range(j-1,j+3)}
  ctr={j:j,(j+1)%6:j+1}
  cent.append([int((i-ctr[i])//6) if i in ctr else 0 for i in range(6)])
  v=V*c
  phys.append((v,span))
 for j in range(6):
  if j in active and j%2:continue
  c=s.zeros(6,1);c[j]=1;Ccols.append(c)
  cent.append([0]*6);phys.append((V*c,{i%6:i for i in range(j-1,j+2)}))
 C=s.Matrix.hstack(*Ccols);T=C*C.T;A=V*T*V.T
 M=s.zeros(6);Ttw=s.zeros(6);exps={}
 for j,(b,span) in enumerate(phys):
  cb=C[:,j];ct=s.Matrix([cb[i]*Z**cent[j][i] for i in range(6)])
  Ttw += ct*ct.subs(Z,1/Z).T
  bt=s.Matrix([b[i]*Z**((i-span[i])//6) if i in span else 0 for i in range(6)])
  assert (Vtw*ct-bt).applyfunc(s.expand)==s.zeros(6,1)
  M+=bt*bt.subs(Z,1/Z).T
  for i,k in product(span,repeat=2):
   delta=span[i]-span[k];e=(i-k-delta)//6
   if (i,k) in exps:assert exps[i,k]==e
   exps[i,k]=e
  factors+=1
 M=M.applyfunc(s.expand)
 for i,k in product(range(6),repeat=2):
  if (i,k) in exps:assert s.expand(M[i,k]-A[i,k]*Z**exps[i,k])==0
  else: assert M[i,k]==A[i,k]==0
  if i!=k and M[i,k]!=0:entries+=1
 assert (M-Vtw*Ttw*Vtw.subs(Z,1/Z).T).applyfunc(s.expand)==s.zeros(6)
 # All forest gauge potentials exist; enforce orientation along every used edge.
 p=[None]*6
 for root in range(6):
  if p[root] is not None:continue
  p[root]=0;changed=True
  while changed:
   changed=False
   for j in E:
    k=(j+1)%6;e=(j-(j+0))//6 - ((k-(j+1))//6)
    if p[j] is not None and p[k] is None:p[k]=p[j]-e;changed=True
    if p[k] is not None and p[j] is None:p[j]=p[k]+e;changed=True
    if p[j] is not None and p[k] is not None:assert p[j]-p[k]==e
 P=s.diag(*[Z**v for v in p])
 assert (Ttw-P*T*P.inv()).applyfunc(s.expand)==s.zeros(6);gauges+=1
 # Real multiplier local rank, all seam masks.
 Mr=M.subs(Z,-1);K=Mr.nullspace()
 assert (Mr*w).applyfunc(s.expand)==s.zeros(6,1)
 for b,span in phys:
  supp=sorted(span);eq=s.Matrix([[u[i]*((-1)**((i-span[i])//6)) for i in supp] for u in K])
  # Negative Python powers of integer -1 would be float; canonicalize exact sign.
  eq=s.Matrix([[u[i]*Q(-1)**((i-span[i])//6) for i in supp] for u in K])
  assert eq.rank()>=2 and eq*s.Matrix([b[i] for i in supp])==s.zeros(eq.rows,1)
  kernels+=1
 masks+=1
print('independent all-tied noalias masks',masks,'actual factors',factors,'Laurent offdiag entries',entries,'forest gauges',gauges,'local real equations',kernels)
