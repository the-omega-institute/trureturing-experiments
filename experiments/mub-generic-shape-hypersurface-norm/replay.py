import itertools,random,math
def verify_candidate(p,C,uroots,roots):
 assert p==433 and all(p%d for d in range(2,math.isqrt(p)+1))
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
    return [Z(4*y[0]*u[0]),J*K,(-Z(2*y[0])+(-J))*(-Z(2*u[0])+(-K))],[2*t-1 for t in x]
 count=0;zeros=0;bad=None;norm=T(1)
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
      for i,(PC,kC) in enumerate(candidates[0]):
       for j,(PD,kD) in enumerate(candidates[1]):
        RR=[u.conj()*v for u,v in zip(PC,PD)]
        P=(RR[0]*RR[1]*RR[2]).conj()
        for k,(_,kE) in enumerate(candidates[2]):
          w=[a-b*c for a,b,c in zip(kE,kC,kD)]
          Q=RR[0].scale(w[0])+RR[1].scale(w[1])+RR[2].scale(w[2]);I=(P*Q.cube()).im
          count+=1
          norm=norm*I
          if I.zero():zeros+=1
          if I.zero() and bad is None:bad=(eps,u,i,j,k)
 print('candidate',p,C,'δ',nonres,'branches',count,'zeros',zeros,'first',bad,flush=True)
 assert count==49152 and zeros==0 and not norm.zero() and norm.b==0
 print('Finite free multiplication norm mod',p,'=',norm)
 return zeros

verify_candidate(433,[190,212,193,293],[59,64,310],[[111,158,199,394],[113,354,378,400],[142,205,281,404]])
