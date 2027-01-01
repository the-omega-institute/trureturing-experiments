from jan02_mub_minimal_cone_replay import *
from math import comb
from itertools import product
from fractions import Fraction as F
import time,sys
def poly_coefs(lam,u,v):
 W=u*v+u+v;U=u+v+1;uv=u*v
 c=[81*U**2-324*W+648*lam*W*uv,
    432*U-lam*(864*U*uv+1728*W**2),
    5184*lam*U*W,
    lam*(-3072*U**2-1536*W)+3072*lam**2*W*uv,
    2048*lam*U-4096*lam**2*U*uv+1024*lam**2*W**2]
 return [a*v**j for j,a in enumerate(c)]
def evalpoly(c,x):
 y=c[-1]
 for a in reversed(c[:-1]):y=y*x+a
 return y
def no_root(c,a,b):
 x=I(I(a).l,I(b).h)
 if evalpoly(c,x).nz():return True
 # Bernstein enclosure for degree 4 on interval [a,b]
 d=[]
 for k in range(5):
  d.append(I(b-a)**k*sum(c[j]*comb(j,k)*I(a)**(j-k) for j in range(k,5)))
 B=[sum(d[j]*F(comb(k,j),comb(4,j)) for j in range(k+1)) for k in range(5)]
 return all(b.l>0 for b in B) or all(b.h<0 for b in B)
def roots_eta(theta,u,v,lev=6):
 lam=I(F(27,8))*theta**2*(1-theta)**2/(theta**2-theta+1)**3
 c=poly_coefs(lam,u,v)
 todo=[(F(0),F(3,8),0)];out=[]
 while todo:
  a,b,n=todo.pop()
  if no_root(c,a,b):continue
  if n==lev:out.append((a,b));continue
  m=(a+b)/2;todo.append((m,b,n+1));todo.append((a,m,n+1))
 # merge adjacent intervals: each root occurs in retained cover
 out.sort();res=[]
 for a,b in out:
  if res and a==res[-1][1]:res[-1]=(res[-1][0],b)
  else:res.append((a,b))
 return res
def face(theta,u,v,eta,epsA,epsB,epsC):
 lam=I(F(27,8))*theta**2*(1-theta)**2/(theta**2-theta+1)**3
 W=u*v+u+v;U=u+v+1;t=v*eta
 ga=eta*(72*W-96*U*t)/(u*(27+128*lam*t**3))
 va=t*ga
 if va.h<=0:return []
 pA=1+I(F(2,3))*va-ga
 pB=1+I(F(2,3))*ga*eta*v/u-ga
 pC=1+I(F(2,3))*ga*eta-ga
 if min(pA.h,pB.h,pC.h)<0:return []
 Esg=ga*u*(I(F(4,3))*t**2-t-I(F(3,8)))+W*eta
 if Esg.l>0:ks=[epsA]
 elif Esg.h<0:ks=[-epsA]
 else:ks=[-1,1]
 mB=-epsB*pB.sqrt();mC=-epsC*pC.sqrt()
 da=(mC-mB)/2;db=(mC+mB)/2
 theta0=theta if epsA==1 else 1-theta
 span=(va/(I(F(2,3))*(theta**2-theta+1))).sqrt()
 out=[]
 for a in ks:
  k=a*pA.sqrt()
  x0=(1+k)/2-span*(theta0+1)/3
  x=[x0,x0+theta0*span,x0+span]
  if any(t.h<=0 or t.l>=S for t in x):continue
  # Compare Heron difference exactly, conservative consistency check.
  mu=epsA*(va**3*(I(F(1,2))-lam)/27).sqrt()
  hdiff=-k*(1+k**2-2*va)/2-4*mu
  if (hdiff-mB*mC).nz():continue
  Hsum=(mB**2+mC**2)/2
  # Optional full support and Heron checks from reconstructed masses.
  def tri(x,delta):
   y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
   rr=y[2]-y[0]-y[1];ii=SQ3*delta
   if (rr**2+ii**2-4*y[0]*y[1]).nz():return None
   return [C(2*y[0]),C(rr,ii),C(-2*y[0]-rr,-ii)]
  L=tri(x,da);B=tri([1-v for v in x],db)
  if L is None or B is None:continue
  out.append(([2*v-1 for v in x],x,L,[a*b for a,b in zip(L,B)],B))
 return out

def mixed(f1,f2,f3):
 m,x,L,T,BL=f1;n,y,M,U,BM=f2;o,z,N,V,BN=f3
 det=[1-a**2-b**2-c**2+2*a*b*c for a,b,c in zip(m,n,o)]
 if any(a.h<0 for a in det):return True
 W=[1+a+b+c for a,b,c in zip(m,n,o)];sd=[a.sqrt() for a in det]
 raw0=[a*c*b.conj() for a,b,c in zip(L,M,N)]
 rawB=[a.conj()*c*b for a,b,c in zip(BL,BM,N)]
 rawC=[a*c.conj()*b.conj() for a,b,c in zip(BL,M,BN)]
 rawD=[a*c*b.conj() for a,b,c in zip(L,BM,BN)]
 rawR=[a.conj()*b for a,b in zip(T,U)]
 def crossreject(real,signs,raw):
  B=[C(a,d*b) for a,b,d in zip(real,sd,signs)]
  A=[B[(i+1)%3].conj()*B[(i+2)%3] for i in range(3)]
  for i,j in [(0,1),(0,2),(1,2)]:
   l=A[i]*raw[j];r=A[j]*raw[i]
   if (l.r-r.r).nz() or (l.i-r.i).nz():return True
  return False
 realB=[4*a-b for a,b in zip(z,W)]
 realC=[4*a-b for a,b in zip(y,W)]
 realD=[4*a-b for a,b in zip(x,W)]
 realR=[a-4*b*c for a,b,c in zip(W,x,y)]
 for signs in product((-1,1),repeat=3):
  neg=tuple(-d for d in signs)
  if crossreject(W,signs,raw0):continue
  if crossreject(realB,neg,rawB):continue
  if crossreject(realC,neg,rawC):continue
  if crossreject(realD,neg,rawD):continue
  if crossreject(realR,neg,rawR):continue
  return False
 return True
def shape_box(box,lev=6):
 theta,a,b,c=[I(I(x).l,I(y).h) for x,y in box]
 if a.h<=b.l or b.h<=c.l:return 'order'
 if min(a.l,b.l,c.l)<=0:return None
 R=[roots_eta(theta,a,b,lev),roots_eta(theta,a,c,lev),roots_eta(theta,b,c,lev)]
 if any(not r for r in R):return 'faceRoot'
 # Avoid enormous cross products when coarse root intervals overlap too much.
 for es in product((-1,1),repeat=4):
  f1=[];f2=[];f3=[]
  for rr,ff,(u,v),(eb,ec) in zip(R,[f1,f2,f3],[(a,b),(a,c),(b,c)],[(es[1],es[2]),(es[1],es[3]),(es[2],es[3])]):
   for l,h in rr:ff.extend(face(theta,u,v,I(I(l).l,I(h).h),es[0],eb,ec))
  if not f1 or not f2 or not f3:continue
  if any(not mixed(*v) for v in product(f1,f2,f3)):return None
 return 'mixedAll'

# raw profile moments, exactly including signed skew
def stats(theta,l,s):
 x=[l,l+theta*s,l+s]
 mean=l+(theta+1)*s/3
 k=2*mean-1
 v=I(F(2,3))*(theta**2-theta+1)*s**2
 mu=(theta+1)*(1-2*theta)*(2-theta)*s**3/27
 Ha=mean**4-mean**2*v+4*mean*mu-v**2/12
 Hb=(1-mean)**4-(1-mean)**2*v-4*(1-mean)*mu-v**2/12
 return x,k,v,mu,Ha,Hb
def tri(x,delta):
 y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
 rr=y[2]-y[0]-y[1];ii=SQ3*delta
 if (rr**2+ii**2-4*y[0]*y[1]).nz():return None
 return [C(2*y[0]),C(rr,ii),C(-2*y[0]-rr,-ii)]
def frame(x,da,db):
 if any(t.h<=0 or t.l>=S for t in x):return None
 L=tri(x,da);B=tri([1-v for v in x],db)
 if L is None or B is None:return None
 return ([2*v-1 for v in x],x,L,[a*b for a,b in zip(L,B)],B)
def quartic_y(v,mu,r):
 return [-16*mu**2-r**2-r*v**2/3-r*v+r/4,
         8*mu*r+8*mu*v-4*mu,
         -r*v-r/2-4*v**2/3,
         4*mu,r/4]
def quartic_y_divided(v,mu,R,t):
 # y variance=t²v, skew=t³mu, shared-other-anchor difference r=t²R.
 # Actual t>0, divide quartic by t²; stable at t=0.
 return [-16*t**4*mu**2-t**2*R**2-t**4*R*v**2/3-t**2*R*v+R/4,
         8*t**3*mu*R+8*t**3*mu*v-4*t*mu,
         -t**2*R*v-R/2-4*t**2*v**2/3,
         4*t*mu,R/4]
def roots_poly(c,lo,hi,lev=8):
 if lo>=hi:return []
 todo=[(lo,hi,0)];out=[]
 while todo:
  a,b,n=todo.pop()
  if no_root(c,a,b):continue
  if n==lev:out.append((a,b));continue
  m=(a+b)/2;todo.append((m,b,n+1));todo.append((a,m,n+1))
 out.sort();res=[]
 for a,b in out:
  if res and a==res[-1][1]:res[-1]=(res[-1][0],b)
  else:res.append((a,b))
 return res
def signs(Ix):
 return [1] if Ix.l>0 else [-1] if Ix.h<0 else [-1,1]
def chart(box,lev=6,y_lev=None):
 theta,l,s,t=[I(I(a).l,I(b).h) for a,b in box]
 if l.l+s.l>=S:return 'supportX'
 if s.h<=0 or t.h<=0:return 'zeroSpan'
 x,k,v,mu,Ha,Hb=stats(theta,l,s)
 if Ha.h<0 or Hb.h<0:return 'HeronX'
 if (Ha+Hb-k**2).h<=0:return 'minXsum'
 if (k**2*v**2+3*k*mu*(1-k**2-2*v)+12*mu**2).h<=0:return 'minXproduct'
 if v.l<=0:return None
 # theta orientation branch for third face; actual theta !=.5 by proven minimal equality exclusion.
 theta_signs=[]
 if theta.l<I(F(1,2)).h:
  theta_signs.append((I(theta.l,min(theta.h,I(F(1,2)).h)),1))
 if theta.h>I(F(1,2)).l:
  theta_signs.append((1-I(max(theta.l,I(F(1,2)).l),theta.h),-1))
 sy=t*s
 vy=I(F(2,3))*(theta**2-theta+1)*sy**2
 muy=(theta+1)*(1-2*theta)*(2-theta)*sy**3/27
 # support bound y for k_y
 lo=max(F(-1),F((2*sy*(theta+1)/3-1).l,S))
 hi=min(F(1),F((1-2*sy*(2-theta)/3).h,S))
 if lo>=hi:return 'supportY'
 for sa,sb in product((-1,1),repeat=2):
  da=sa*Ha.sqrt();db=sb*Hb.sqrt()
  KB=db-da;KC=db+da
  RB=KB**2-k**2;RC=KC**2-k**2
  if RB.h<=0 or RC.h<=0:continue
  f1=frame(x,da,db)
  if f1 is None:continue
  RC=I(max(0,RC.l),RC.h);RB=I(max(0,RB.l),RB.h)
  den=v+I(F(3,2))*RC
  if den.l<=0:return None
  wC=v/den
  rr=t**2*RB
  ry=roots_poly(quartic_y_divided(v,mu,RB,t),lo,hi,y_lev or lev)
  for a,b in ry:
   ky=I(I(a).l,I(b).h)
   mY=(1+ky)/2;ly=mY-(theta+1)*sy/3
   y,_,_,_,HaY,HbY=stats(theta,ly,sy)
   if HaY.h<0 or HbY.h<0:continue
   PB=ky**2+rr
   PD=2*(HaY+HbY)-PB
   RD=PD-ky**2
   if PB.h<0 or PD.h<0 or RD.h<=0:continue
   if (RD* v-RC*vy).nz()==False:
    # no need to enforce distinctness here; only exact equality is forbidden, intervals may cross.
    pass
   for signB,signD in product(signs(KB),(-1,1)):
    KBY=signB*PB.sqrt();KDY=signD*PD.sqrt()
    dtest=-ky*(1+ky**2-2*vy)/2-4*muy
    if (KBY*KDY-dtest).nz():continue
    daY=(KDY-KBY)/2;dbY=(KDY+KBY)/2
    if (daY**2-HaY).nz() or (dbY**2-HbY).nz():continue
    f2=frame(y,daY,dbY)
    if f2 is None:continue
    RD=I(max(0,RD.l),RD.h)
    den2=vy+I(F(3,2))*RD
    if den2.l<=0:return None
    wD=vy/den2
    # A is smallest (wC,wD<1), clamp interval to actual (0,1)
    wC=I(max(wC.l,0),min(wC.h,S));wD=I(max(wD.l,0),min(wD.h,S))
    if min(wC.h,wD.h)<=0 or wC.l>wC.h or wD.l>wD.h:continue
    if min(wC.l,wD.l)<=0:return None
    for th,ea in theta_signs:
     rz=roots_eta(th,wC,wD,lev)
     for aa,bb in rz:
      et=I(I(aa).l,I(bb).h)
      if (wD*et-I(F(3,8))*wC).l>=0:continue
      for ec in signs(KC): # other skew sign is opposite mean sign
       ed=-signD
       for f3 in face(th,wC,wD,et,ea,-ec,ed):
        if (f3[1][2]-f3[1][0]-sy).l>0:continue # ACD smallest span
        if not mixed(f1,f2,f3):return None
 return 'mixedAll'
