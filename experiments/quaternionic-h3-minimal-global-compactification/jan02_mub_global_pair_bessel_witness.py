from jan02_mub_minimal_cone_replay import I,S,SQ3
from fractions import Fraction as F
from itertools import combinations
C0=I(I(F("1.2599210498948731647672106072782283505")).l,I(F("1.2599210498948731647672106072782283506")).h)
assert C0.l**3<2*S**3<C0.h**3
X=[C0*F(100001,100000),C0*(1+SQ3*F(1,1000)),C0*(1+SQ3*F(1,250)),C0*(1+SQ3*10)]
assert C0.h<X[0].l and all(X[i].h<X[i+1].l for i in range(3))
eps=[1,1,-1,-1]
faces=list(combinations(range(4),3))
Rcenters=['6.296604228931072897652999693098','64.69924960205152447622348638276','67.20599003615613630517235868704','70.92867403410270251937036896449']
Zcenters=[
 [['-0.339419649126','-0.000716311722','0.340135960849'],['-0.335259659213','-0.009426291190','0.344685950402'],['-0.349984329016','0.018847159169','0.331137169847']],
 [['-0.098793111429','-0.000208493126','0.099001604555'],['-0.097582284807','-0.002743661536','0.100325946343'],['-0.488784520079','0.242592830118','0.246191689960']],
 [['-0.095204533822','-0.000200919787','0.095405453609'],['-0.098167843184','0.005286479457','0.092881363727'],['-0.471029828908','0.233780847328','0.237248981579']],
 [['-0.089218211838','-0.002508494002','0.091726705840'],['-0.093136693151','0.005015544797','0.088121148354'],['-0.446889319527','0.221799464427','0.225089855100']]]
def opposite(a,b):return (a.h<0 and b.l>0) or (a.l>0 and b.h<0)
def bracket(center,width):
 a=F(center)-width;b=F(center)+width
 return a,b,I(I(a).l,I(b).h)
def poly(P,x):
 t=P[0]
 for c in P[1:]:t=t*x+c
 return t
Fdata={}
for t,Rc,Zc in zip(faces,Rcenters,Zcenters):
 C=[X[a] for a in t];W=sum(C);U=C[0]*C[1]+C[0]*C[2]+C[1]*C[2];V=C[0]*C[1]*C[2]
 P=[81*U**2-324*V*W+648*W,432*U*V-864*U-1728*W**2,5184*U*W,-3072*U**2-1536*V*W+3072*W,2048*U*V-4096*U+1024*W**2]
 lo,hi,R=bracket(Rc,F(1,10**20))
 assert R.l>(I(F(8,3))*C[2]).h
 assert opposite(poly(P,I(lo)),poly(P,I(hi))),t
 h=(72*W*R-96*U)/(128+27*R**3)
 assert h.l>0
 v=[h*a for a in C];mu=[(h**3*(a**3/2-1)/27).sqrt() for a in C]
 E=[4*h**2*a**2/3-R*h**2*a+W*h-3*R**2*h**2/8 for a in C]
 kp=[a/(12*b) for a,b in zip(E,mu)]
 d0=-kp[0]*(1+kp[0]**2-2*v[0])/2-4*mu[0]
 es=eps[t[0]]*eps[t[1]]*eps[t[2]]
 assert (d0*es).l>0,t
 k=[eps[a]*z for a,z in zip(t,kp)]; mu=[eps[a]*z for a,z in zip(t,mu)]
 xp=[]
 for a,vv,mm,kk,cent in zip(t,v,mu,k,Zc):
  xx=[]
  for cc in cent:
   aa,bb,zz=bracket(cc,F(1,10**7))
   f=lambda u:u**3-vv*u/2-mm
   assert opposite(f(I(aa)),f(I(bb))),(t,a,cc)
   xx.append(zz+(1+kk)/2)
  assert all(z.l>0 and z.h<S for z in xx) and xx[0].h<xx[1].l and xx[1].h<xx[2].l
  xp.append(xx)
 Fdata[t]={'R':R,'h':h,'v':dict(zip(t,v)),'k':dict(zip(t,k)),'x':dict(zip(t,xp)),'T':1-h*R/2}
# All twelve local Gram matrices positive definite.
gaps=[]
for a in range(4):
 ts=[t for t in faces if a in t]
 for m,n,o in zip(*[[2*z-1 for z in Fdata[t]['x'][a]] for t in ts]):
  assert all(-S<z.l<=z.h<S for z in (m,n,o))
  g=1-m*m-n*n-o*o+2*m*n*o
  assert g.l>I(F(1,1000)).h
  gaps.append(g.l)
# New pair CD trace necessary inequality violates by >1/10.
t,u=Fdata[(0,2,3)],Fdata[(1,2,3)];a,b=2,3
A=t['k'][a]**2+2*t['v'][b]/3;B=u['k'][a]**2+2*u['v'][b]/3
den=(A*B).sqrt()
U=(t['k'][a]*u['k'][a]+2*(t['v'][b]*u['v'][b]).sqrt()/3)/den
V=(t['k'][b]*u['k'][b]+2*(t['v'][a]*u['v'][a]).sqrt()/3)/den
rad=(1-U**2)*(1-V**2)
# Both |U|,|V|≤1 exact by Cauchy. Clamp individually for interval only if needed.
U=I(max(-S,U.l),min(S,U.h));V=I(max(-S,V.l),min(S,V.h))
rad=(1-U**2)*(1-V**2)
gap=2*u['T']+t['T']*(1+U*V)-(t['T']**2-A).sqrt()*rad.sqrt()-2
assert gap.l>I(F(1,10)).h,gap
print('PASS four exact physical shape quartic root brackets, coherent skew signs, twelve positive Gram rows; pair CD projection trace gap >1/10, interval',gap)
