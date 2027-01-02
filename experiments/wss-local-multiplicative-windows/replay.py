from fractions import Fraction as F
from bisect import bisect
R=F(15)
# segments (left,right,slope,offset) cover [0,R]
def aff(a=0,b=0):return [(F(0),R,F(a),F(b))]
def ev(xs,t):
 for l,r,a,b in xs:
  if l<=t<=r:return a*t+b
 raise Exception
def coeff(xs,t):
 for l,r,a,b in xs:
  if l<t<r:return a,b
 raise Exception
def op(f,g,kind):
 xx=sorted(set([z for l,r,a,b in f+g for z in [l,r]])); out=[]
 for l,r in zip(xx,xx[1:]):
  a,b=coeff(f,(l+r)/2);c,d=coeff(g,(l+r)/2)
  zz=[l,r]
  if kind in ['min','max'] and a!=c:
   t=(d-b)/(a-c)
   if l<t<r:zz=[l,t,r]
  for s,t in zip(zz,zz[1:]):
   if kind=='add':A,B=a+c,b+d
   elif kind=='sub':A,B=a-c,b-d
   else:
    mid=(s+t)/2
    use=(a*mid+b<=c*mid+d) if kind=='min' else (a*mid+b>=c*mid+d)
    A,B=(a,b) if use else (c,d)
   if out and out[-1][2:]==(A,B):out[-1]=(out[-1][0],t,A,B)
   else:out.append((s,t,A,B))
 return out
def plus(*fs):
 r=aff()
 for f in fs:r=op(r,f,'add')
 return r
def neg(f):return [(l,r,-a,-b) for l,r,a,b in f]
def scale(f,k):return [(l,r,a*k,b*k) for l,r,a,b in f]
def mn(*fs):
 r=fs[0]
 for f in fs[1:]:r=op(r,f,'min')
 return r
def mx(*fs):
 r=fs[0]
 for f in fs[1:]:r=op(r,f,'max')
 return r
def prof(a,b,tau):
 o=mn(aff(0,F(2,3)),aff(tau/2));e=mn(aff(0,F(1,3)),aff(a/2));j=plus(o,e)
 t=aff((b-a)/2)
 ze=scale(mx(aff(),plus(mn(aff(0,F(2,3)),aff(b)),aff(-a))),F(1,2))
 zo=scale(mx(aff(),plus(aff(b),neg(mx(aff(a),aff(1,-F(4,3)))))),F(1,2))
 v=scale(mx(aff(),plus(mn(aff(0,F(2,3)),aff(b)),neg(mx(aff(a),aff(1,-F(4,3)))))),F(1,2))
 z=plus(ze,zo);m=plus(t,neg(z),scale(v,2))
 uo=scale(mx(aff(),mn(aff(0,F(4,3)),aff(tau),aff(1,-F(2,3)),aff(2,-F(4,3)))),F(1,2))
 ue=scale(mx(aff(),mn(aff(0,F(2,3)),aff(a),aff(1,-F(4,3)))),F(1,2));u=plus(uo,ue)
 h=mx(aff(),plus(scale(j,2),z,aff(0,-1),neg(mn(u,m))))
 bas=mx(aff(),plus(scale(j,2),z,aff(0,-1),neg(mn(u,plus(m,scale(mn(uo,ue),2))))))
 return plus(h,neg(bas))
q1=prof(F(1,5),F(1,3),F(2,3))
q2=prof(F(1,3),F(3,5),F(2,5))
q=scale(plus(q1,q2),F(1,2))
def area(f,a,b):
 return sum((s*(r2*r2-l2*l2)/2+c*(r2-l2) for l,r,s,c in f if (l2:=max(l,a))<(r2:=min(r,b))),F(0))
print('q segments',q)
budget=F(89,27)-F(661,1638)-F(77,250)-F(69041,10**6)-F(13,540)
print('budget',budget,'total',area(q,F(0),R))
for a,b in [(F(3),F(19,2)),(F(3),F(48,5)),(F(3),F(29,3)),(F(3),F(39,4)),(F(3),F(10)),(F(2,1),F(8))]:
 D=area(q,a,b)-budget;print(a,b,b/a,area(q,a,b),D,float(D))

assert area(q,F(0),R)==F(34,9)
assert max(ev(q,t) for l,r,a,b in q for t in [l,r])==F(11,18)
D1=area(q,F(3),F(19,2))-budget
D2=area(q,F(3),F(10))-budget
assert D1==F(5709079,819000000)>0
assert D2==F(77371579,819000000)>0
assert D1/F(11,18)/F(13,2)==F(5709079,3253250000)>F(175,100000)
assert D2/F(11,18)/7==F(77371579,3503500000)>F(22,1000)
# exact rational checks on each complete affine segment against original definitions
def raw(x,a,b,tau):
 O=min(F(2,3),tau*x/2); E=min(F(1,3),a*x/2); j=O+E;t=(b-a)*x/2
 ze=max(F(0),min(F(2,3),b*x)-a*x)/2
 zo=max(F(0),b*x-max(a*x,x-F(4,3)))/2
 v=max(F(0),min(F(2,3),b*x)-max(a*x,x-F(4,3)))/2
 z=ze+zo;m=t-z+2*v
 uo=max(F(0),min(F(4,3),tau*x,x-F(2,3),2*x-F(4,3)))/2
 ue=max(F(0),min(F(2,3),a*x,x-F(4,3)))/2;u=uo+ue
 h=max(F(0),2*j+z-1-min(u,m))
 bas=max(F(0),2*j+z-1-min(u,m+2*min(uo,ue)))
 return h-bas
for i in range(15001):
 x=F(i,1000)
 assert ev(q,x)==(raw(x,F(1,5),F(1,3),F(2,3))+raw(x,F(1,3),F(3,5),F(2,5)))/2
print('PASS',len(q),'exact affine segments; 15001 raw profile checks; both local densities')

assert max(ev(q1,t) for l,r,a,b in q1 for t in [l,r])==F(2,3)
a,b=F(9,4),F(225,16)
assert b/a==F(25,4)
I=area(q1,a,b)/2
assert I==F(115661,46080)
D=I-budget
assert D==F(240642139,13104000000)>0
assert D*2/F(2,3)/(b-a)==F(240642139,51597000000)>F(466,100000)
assert D/F(2,3)/a==F(240642139,19656000000)>F(1224,100000)
print('PASS separate split/inert exact interval integral and ratio')
