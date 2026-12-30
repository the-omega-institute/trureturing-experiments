import itertools,random,math
def verify_candidate(p,C,uroots,roots):
 assert all(p%d for d in range(2,math.isqrt(p)+1))
 sq={}
 for x in range(p):sq.setdefault(x*x%p,x)
 nonres=next(x for x in range(2,p) if x not in sq)
 g=sq[3];assert g*g%p==3; assert pow(nonres,(p-1)//2,p)==p-1; assert len(set(C))==4
 class T:
    __slots__=('a','b')
    def __init__(self,a,b=0):
      if isinstance(a,T):self.a,self.b=a.a,a.b
      else:self.a,self.b=a%p,b%p
    def __add__(self,o):
      if not isinstance(o,T):o=T(o)
      return T(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return T(-self.a,-self.b)
    def __sub__(self,o):return self+-T(o)
    def __rsub__(self,o):return T(o)+-self
    def __mul__(self,o):
      if not isinstance(o,T):o=T(o)
      return T(self.a*o.a+nonres*self.b*o.b,self.a*o.b+self.b*o.a)
    __rmul__=__mul__
    def inv(self):
      n=(self.a*self.a-nonres*self.b*self.b)%p;assert n
      v=pow(n,-1,p);return T(self.a*v,-self.b*v)
    def __truediv__(self,o):return self*T(o).inv()
    def __rtruediv__(self,o):return T(o)*self.inv()
    def __pow__(self,n):
      z=T(1);x=self
      while n:
        if n&1:z=z*x
        x=x*x;n//=2
      return z
    def zero(self):return self.a==0 and self.b==0
    def __repr__(self):return f'({self.a},{self.b})'
 class Z:
    __slots__=('re','im')
    def __init__(self,a,b=0):self.re,self.im=T(a),T(b)
    def __add__(self,o):return Z(self.re+o.re,self.im+o.im)
    def __neg__(self):return Z(-self.re,-self.im)
    def __mul__(self,o):return Z(self.re*o.re-self.im*o.im,self.re*o.im+self.im*o.re)
    def scale(self,o):return Z(self.re*o,self.im*o)
    def conj(self):return Z(self.re,-self.im)
    def cube(self):return self*self*self
 def sqrtbase(x):
    if x in sq:return T(sq[x])
    return T(0,sq[x*pow(nonres,-1,p)%p])
 half=pow(2,-1,p);third=pow(3,-1,p);inv27=pow(27,-1,p)
 m=[sq[(x**3*half-1)*inv27%p] for x in C]
 assert all(m0 and m0*m0%p==(x**3*half-1)*inv27%p for m0,x in zip(m,C))
 assert len(set(uroots))==3 and all((u*u*u-C[0]*half*u-m[0])%p==0 for u in uroots)
 print('Field',p,'sqrt3',g,'quadratic nonresidue',nonres,'m roots',m,'common cubic roots',uroots)
 basefaces=[]
 faces=[(0,1,2),(0,1,3),(0,2,3)]
 for t,rs in zip(faces,roots):
    vals=[C[i] for i in t];W=sum(vals)%p;U=(vals[0]*vals[1]+vals[0]*vals[2]+vals[1]*vals[2])%p
    co=[(81*U*U-324*W*(vals[0]*vals[1]*vals[2])+648*W)%p,(432*U*(vals[0]*vals[1]*vals[2])-864*U-1728*W*W)%p,5184*U*W%p,(-3072*U*U-1536*W*(vals[0]*vals[1]*vals[2])+3072*W)%p,(2048*U*(vals[0]*vals[1]*vals[2])-4096*U+1024*W*W)%p]
    assert co[0] and len(set(rs))==4
    for R in rs:
      ev=0
      for k in co:ev=(ev*R+k)%p
      assert ev==0 and (128+27*R**3)%p and (72*W*R-96*U)%p
    v=[]
    for R in rs:
      h=(72*W*R-96*U)*pow((128+27*R**3)%p,-1,p)%p;assert h
      s=sqrtbase(h);assert (s*s-T(h)).zero()
      E=[(4*h*h*c*c*third-R*h*h*c+W*h-3*R*R*h*h*pow(8,-1,p))%p for c in vals]
      for ss in [s,-s]:
        v.append((ss,[T(e)/(12*h*ss) for e in E]))
    assert len(v)==8
    basefaces.append(v)
 def prodv(x,ki,kj):
    da=(kj-ki)*half;db=(kj+ki)*half
    y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
    u=[(1-x[(i+1)%3])*(1-x[(i+2)%3]) for i in range(3)]
    J=Z(y[2]-y[0]-y[1],g*da);K=Z(u[2]-u[0]-u[1],g*db)
    return [Z(4*y[0]*u[0]),J*K,(-Z(2*y[0])+(-J))*(-Z(2*u[0])+(-K))],[2*t-1 for t in x],[Z(2*y[0]),J,-Z(2*y[0])+(-J)]
 count=0;zeros=0;zerosB=0;joint=0;bad=None;badjoint=None;norm=T(1);mincoeff=T(1);mincoeff3=T(1);Jjointzeros=0
 for eps in itertools.product([-1,1],repeat=4):
    ms=[e*x%p for e,x in zip(eps,m)]
    for u in itertools.permutations(uroots if eps[0]==1 else [(-x)%p for x in uroots]):
      candidates=[]
      for face,vs in zip(faces,basefaces):
        rs=[]
        for s,kbase in vs:
          k=[v*pow(ms[i],-1,p) for v,i in zip(kbase,face)]
          x=[(1+k[0])*half+s*uj for uj in u]
          rs.append(prodv(x,k[1],k[2]))
        candidates.append(rs)
      for i,(PC,kC,LC) in enumerate(candidates[0]):
       for j,(PD,kD,LD) in enumerate(candidates[1]):
        RR=[u.conj()*v for u,v in zip(PC,PD)]
        P=(RR[0]*RR[1]*RR[2]).conj()
        for k,(_,kE,LE) in enumerate(candidates[2]):
          w=[a-b*c for a,b,c in zip(kE,kC,kD)]
          Q=RR[0].scale(w[0])+RR[1].scale(w[1])+RR[2].scale(w[2]);I=(P*Q.cube()).im
          Uarr=[u*v*w.conj() for u,v,w in zip(LC,LE,LD)]
          ww=[1+a+b+c for a,b,c in zip(kC,kD,kE)]
          QB=Uarr[0].scale(ww[0])+Uarr[1].scale(ww[1])+Uarr[2].scale(ww[2])
          IB=((Uarr[0]*Uarr[1]*Uarr[2]).conj()*QB.cube()).im
          count+=1
          if IB.zero():zerosB+=1
          if I.zero():
             mincoeff=mincoeff*IB
             if not IB.zero():mincoeff3=mincoeff3*IB
             else:
                ell=[(1-v*v)*(1-w*w)*pow(16,-1,p) for v,w in zip(kC,kD)]
                Tden=(256*ell[1]*ell[2])**2*ell[0]*ell[1]*ell[2]*(Q.re*Q.re+Q.im*Q.im)
                N2=P*RR[2]*Q*Q
                J01=Tden*Tden*(w[0]*w[0]*ell[1]+w[1]*w[1]*ell[0])-2*Tden*w[0]*w[1]*N2.re-16*N2.im*N2.im
                mincoeff3=mincoeff3*J01
                if J01.zero():Jjointzeros+=1
          else:
             mincoeff=mincoeff*I;mincoeff3=mincoeff3*I
          if I.zero() and IB.zero():
             joint+=1
             if badjoint is None:badjoint=(eps,u,i,j,k)
          norm=norm*I
          if I.zero():zeros+=1
          if I.zero() and bad is None:bad=(eps,u,i,j,k)
 print('candidate',p,C,'δ',nonres,'branches',count,'zeros',zeros,'first',bad,flush=True)
 print('Bargmann zeros',zerosB,'joint zeros',joint,'first joint',badjoint,'min coefficient',mincoeff,'joint J01 zeros',Jjointzeros,'min coeff triple',mincoeff3)
 return zeros,zerosB,joint,mincoeff.a,mincoeff.b,Jjointzeros,mincoeff3.a,mincoeff3.b


assert verify_candidate(433,[190,253,17,210],[59,64,310],[[241,254,343,384],[31,261,297,312],[334,408,412,432]])==(32,184,0,243,0,0,243,0)
assert verify_candidate(601,[454,349,164,306],[308,398,496],[[155,218,329,549],[130,330,367,583],[57,260,287,316]])==(288,536,24,0,0,0,4,0)
assert verify_candidate(433,[66,216,287,307],[224,258,384],[[5,69,114,197],[1,4,34,247],[58,65,128,258]])==(64,536,0,383,0,0,383,0)
p=433;c,a,b,d=66,216,287,307
D=(c**3*pow(2,-1,p)-1)%p;u=(a-c)%p;w=(b-c)%p
A=u*(3*c*c*u+8*D)%p;B=4*D*u*(3*c+2*u)%p;E=-4*D*D%p
assert (D,u,w,A,B,E)==(424,150,221,76,163,109)
assert (A*w*w+B*w+E)%p==0 and (2*A*w+B)%p==414
print('All coefficient products and zero-face simple root exact PASS')

import math,itertools
def derivative_branch(p,C,roots,eps,uroot,indices):
 sq={}
 for x in range(p):sq.setdefault(x*x%p,x)
 nr=next(x for x in range(2,p) if x not in sq);g=sq[3]
 class T:
    def __init__(self,a,b=0):
      if isinstance(a,T):self.a,self.b=a.a,a.b
      else:self.a,self.b=a%p,b%p
    def __add__(self,o):
      o=T(o);return T(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return T(-self.a,-self.b)
    def __sub__(self,o):return self+-T(o)
    def __rsub__(self,o):return T(o)+-self
    def __mul__(self,o):
      o=T(o);return T(self.a*o.a+nr*self.b*o.b,self.a*o.b+self.b*o.a)
    __rmul__=__mul__
    def inv(self):
      n=(self.a*self.a-nr*self.b*self.b)%p;assert n
      v=pow(n,-1,p);return T(self.a*v,-self.b*v)
    def __truediv__(self,o):return self*T(o).inv()
    def __rtruediv__(self,o):return T(o)*self.inv()
    def __pow__(self,n):
      z=T(1);x=self
      while n:
        if n&1:z=z*x
        x=x*x;n//=2
      return z
    def zero(self):return self.a==0 and self.b==0
    def __repr__(self):return f'({self.a},{self.b})'
 class D:
    def __init__(self,v,d=None):
      if isinstance(v,D): self.v,self.d=v.v,v.d
      else:self.v=T(v);self.d=[T(0)]*4 if d is None else [T(x) for x in d]
    def __add__(self,o):
      o=D(o);return D(self.v+o.v,[a+b for a,b in zip(self.d,o.d)])
    __radd__=__add__
    def __neg__(self):return D(-self.v,[-a for a in self.d])
    def __sub__(self,o):return self+-D(o)
    def __rsub__(self,o):return D(o)+-self
    def __mul__(self,o):
      o=D(o);return D(self.v*o.v,[a*o.v+self.v*b for a,b in zip(self.d,o.d)])
    __rmul__=__mul__
    def inv(self):
      w=self.v.inv();return D(w,[-a*w*w for a in self.d])
    def __truediv__(self,o):return self*D(o).inv()
    def __rtruediv__(self,o):return D(o)*self.inv()
    def __pow__(self,n):
      z=D(1);x=self
      while n:
        if n&1:z=z*x
        x=x*x;n//=2
      return z
    def __repr__(self):return f'{self.v} grad={self.d}'
 class Z:
    def __init__(self,a,b=0):self.re,self.im=D(a),D(b)
    def __add__(self,o):return Z(self.re+o.re,self.im+o.im)
    def __neg__(self):return Z(-self.re,-self.im)
    def __mul__(self,o):return Z(self.re*o.re-self.im*o.im,self.re*o.im+self.im*o.re)
    def scale(self,o):return Z(self.re*o,self.im*o)
    def conj(self):return Z(self.re,-self.im)
    def cube(self):return self*self*self
    def normsq(self):return self.re*self.re+self.im*self.im
 def sqrtbase(x):
    if x in sq:return T(sq[x])
    return T(0,sq[x*pow(nr,-1,p)%p])
 CC=[D(v,[int(i==j) for j in range(4)]) for i,v in enumerate(C)]
 M=[(x**3/2-1)/27 for x in CC]
 m=[]
 for i,x in enumerate(M):
    val=T(eps[i]*sq[x.v.a]);assert (val*val-x.v).zero()
    m.append(D(val,[a/(2*val) for a in x.d]))
 u=[]
 for uu in uroot:
    val=T(uu);assert (val**3-CC[0].v*val/2-m[0].v).zero()
    den=3*val**2-CC[0].v/2;assert not den.zero()
    u.append(D(val,[(a*val/2+b)/den for a,b in zip(CC[0].d,m[0].d)]))
 faces=[(0,1,2),(0,1,3),(0,2,3)]
 rows=[]
 for face,rs,idx in zip(faces,roots,indices):
    vals=[CC[i] for i in face];c,a,b=vals;W=c+a+b;U=c*a+c*b+a*b;V=c*a*b
    co=[81*U*U-324*V*W+648*W,432*U*V-864*U-1728*W*W,5184*U*W,-3072*U*U-1536*V*W+3072*W,2048*U*V-4096*U+1024*W*W]
    R0=T(rs[idx//2]);pol=D(0);der=T(0)
    for v in co:
      der=der*R0+pol.v;pol=pol*D(R0)+v
    assert pol.v.zero() and not der.zero()
    R=D(R0,[-a/der for a in pol.d])
    h=(72*W*R-96*U)/(128+27*R**3)
    s0=sqrtbase(h.v.a)
    if idx%2:s0=-s0
    assert (s0*s0-h.v).zero()
    s=D(s0,[a/(2*s0) for a in h.d])
    E=[4*h*h*x*x/3-R*h*h*x+W*h-3*R*R*h*h/8 for x in vals]
    kk=[e/(12*s**3*m[i]) for e,i in zip(E,face)]
    x=[(1+kk[0])/2+s*z for z in u]
    da=(kk[2]-kk[1])/2;db=(kk[2]+kk[1])/2
    y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
    b=[(1-x[(i+1)%3])*(1-x[(i+2)%3]) for i in range(3)]
    J=Z(y[2]-y[0]-y[1],g*da);K=Z(b[2]-b[0]-b[1],g*db)
    P=[Z(4*y[0]*b[0]),J*K,(-Z(2*y[0])+(-J))*(-Z(2*b[0])+(-K))]
    L=[Z(2*y[0]),J,-Z(2*y[0])+(-J)]
    rows.append((P,[2*t-1 for t in x],L,x))
 PC,kC,LC,xC=rows[0];PD,kD,LD,xD=rows[1];PE,kE,LE,xE=rows[2]
 RR=[a.conj()*b for a,b in zip(PC,PD)]
 w=[a-b*c for a,b,c in zip(kE,kC,kD)]
 Q=sumz(RR,w,Z)
 P=RR[0]*RR[1]*RR[2]
 I=(P.conj()*Q.cube()).im
 UU=[a*b*c.conj() for a,b,c in zip(LC,LE,LD)]
 ww=[1+a+b+c for a,b,c in zip(kC,kD,kE)]
 QB=sumz(UU,ww,Z);IB=((UU[0]*UU[1]*UU[2]).conj()*QB.cube()).im
 ell=[x*(1-x)*y*(1-y) for x,y in zip(xC,xD)]
 Tden=(256*ell[1]*ell[2])**2*ell[0]*ell[1]*ell[2]*Q.normsq()
 Ns=[P.conj()*t*Q*Q for t in RR]
 JJ=[Tden*Tden*(w[i]**2*ell[j]+w[j]**2*ell[i])-2*Tden*w[i]*w[j]*Ns[3-i-j].re-16*Ns[3-i-j].im**2 for i,j in [(0,1),(0,2),(1,2)]]
 print('p',p,'C',C,'eps',eps,'uroot',uroot,'indices',indices)
 print('I',I,'IB',IB,'J',[x.v for x in JJ])
 print('supports nonzero',all(not (x*(1-x)).v.zero() for xx in [xC,xD,xE] for x in xx))
 for i,j in itertools.combinations(range(4),2):
    det=I.d[i]*IB.d[j]-I.d[j]*IB.d[i]
    if not det.zero(): print('Jacobian minor',i,j,det)
 return I,IB,JJ
def sumz(arr,w,Z):
 q=Z(0)
 for a,b in zip(arr,w):q=q+a.scale(b)
 return q

I,B,J=derivative_branch(433,[190,253,17,210],[[241,254,343,384],[31,261,297,312],[334,408,412,432]],(-1,-1,-1,-1),(123,374,369),(4,5,2))
assert I.v.zero() and (B.v.a,B.v.b)==(77,0) and (I.d[0].a,I.d[0].b)==(197,0)
assert [(x.v.a,x.v.b) for x in J]==[(90,0),(107,0),(79,0)]
I,B,J=derivative_branch(601,[454,349,164,306],[[155,218,329,549],[130,330,367,583],[57,260,287,316]],(-1,-1,-1,-1),(293,203,105),(6,1,6))
assert I.v.zero() and B.v.zero()
minor=I.d[0]*B.d[1]-I.d[1]*B.d[0]
assert (minor.a,minor.b)==(438,0)
assert [(x.v.a,x.v.b) for x in J]==[(579,0),(127,0),(343,0)]
print('Simple and regular-joint dual-number Hensel certificates exact PASS')
