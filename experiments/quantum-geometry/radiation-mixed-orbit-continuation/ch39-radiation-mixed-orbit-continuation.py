"""A posteriori uniform anti-periodic orbit certificate by polynomial residuals."""
from pathlib import Path
from fractions import Fraction as Q
from runpy import run_path
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
from argparse import ArgumentParser
from functools import lru_cache
import math
import time

ROOT = Path(__file__).resolve().parent.parent
SCALE = 1 << 160
DEG = 10

class Poly:
    """Polynomial in two variables in [-1,1], with uniform error enclosure."""
    def __init__(self, coeff, err=0):
        self.coeff = {k:v for k,v in coeff.items() if v}
        self.err = err

    @staticmethod
    @lru_cache(maxsize=8192)
    def constant(x):
        q = Q(x)*SCALE
        return Poly({(0,0):int(q)}, int(q != int(q)))

    def __add__(self, rhs):
        rhs = poly(rhs)
        out = self.coeff.copy()
        for k,v in rhs.coeff.items():
            out[k] = out.get(k,0)+v
        return Poly(out,self.err+rhs.err)
    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.coeff.items()},self.err)

    def __sub__(self,rhs):return self+-poly(rhs)
    def __rsub__(self,rhs):return poly(rhs)+-self

    def __mul__(self,rhs):
        rhs=poly(rhs)
        out={}
        lost=0
        for (i,j),a in self.coeff.items():
            for (k,l),b in rhs.coeff.items():
                if i+j+k+l<=DEG:
                    key=(i+k,j+l)
                    out[key]=out.get(key,0)+a*b
                else:lost+=abs(a*b)
        # All discarded/truncation and input errors enter the uniform remainder.
        lost += self.err*sum(abs(a) for a in rhs.coeff.values())
        lost += rhs.err*sum(abs(a) for a in self.coeff.values())
        lost += self.err*rhs.err
        err=(lost+SCALE-1)//SCALE
        ans={}
        for k,v in out.items():
            ans[k],tail=divmod(v,SCALE)
            err+=int(tail!=0)
        return Poly(ans,err)
    __rmul__=__mul__

    def __pow__(self,n):
        out=poly(1)
        for _ in range(n):out=out*self
        return out

    def time_one(self):
        out={}
        for (i,j),v in self.coeff.items():
            out[0,j]=out.get((0,j),0)+v
        return Poly(out,self.err)

    def enclosure(self):
        c=self.coeff.get((0,0),0)
        e=self.err+sum(abs(v) for k,v in self.coeff.items() if k!=(0,0))
        return I(Q(c-e,SCALE),Q(c+e,SCALE))

def poly(x):
    return x if isinstance(x,Poly) else Poly.constant(x)

def load(first,two):
    global I,zero,one
    assert sha256(first.read_bytes()).hexdigest()=='a8e6b3034eefc3fa898758d653caa678a6e4e557681e944b6e1eb7d75732a5aa'
    assert sha256(two.read_bytes()).hexdigest()=='1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f'
    m=run_path(str(first))
    I,zero,one=m['I'],m['zero'],m['one']
    with redirect_stdout(StringIO()):raw=run_path(str(two))['tables']()
    return raw

def powers(x,maxpower=5):
    y=[1]
    for _ in range(maxpower): y.append(y[-1]*x)
    return y

def parts(table,t,z,X,phase,degree=1):
    """Return H^4 G, Q=H^5 D, N=2H^4(J G_z-G_theta z)
    and their requested z derivatives. Generic exact polynomial/interval/float.
    """
    H=1+t*t
    u=[1-t*t,2*t]
    if phase:u=[-u[1],u[0]]
    up=[powers(a,5) for a in u]
    zp=[powers(a,5) for a in z]
    hp=powers(H,4);xp=powers(X,6)
    # derivative multiindices in z, to order degree+1.
    indices=[(i,j) for i in range(degree+2) for j in range(degree+2-i)]
    G={k:0 for k in indices};Gt=G.copy();D=G.copy()
    for (p,q,k,l,j),c in table.items():
        base=c*xp[j]*hp[4-p-q]
        u0=up[0][p]*up[1][q]
        ut=0
        if p:ut-=p*up[0][p-1]*up[1][q+1]
        if q:ut+=q*up[0][p+1]*up[1][q-1]
        Gu=base*u0; Tu=base*ut
        d=-(p+q)
        for a,b in indices:
            if a>k or b>l: continue
            zz=math.prod(range(k-a+1,k+1))*math.prod(range(l-b+1,l+1))*zp[0][k-a]*zp[1][l-b]
            G[a,b]+=Gu*zz
            Gt[a,b]+=Tu*zz
            if d:D[a,b]+=d*Gu*zz
    N=[];Qrow=[]
    for a,b in indices:
        if a+b>degree:continue
        deriv=(a,b)
        Qrow.append((deriv,H*D[deriv]))
        N0=2*(G[a,b+1]-Gt[a,b]*z[0]-(a*Gt[a-1,b] if a else 0))
        N1=2*(-G[a+1,b]-Gt[a,b]*z[1]-(b*Gt[a,b-1] if b else 0))
        N.append((deriv,[N0,N1]))
    return G[0,0],dict(Qrow),dict(N)

def eval_f(table,t,z,X,phase):
    _,q,n=parts(table,t,z,X,phase)
    Q0=q[0,0]
    f=[x/Q0 for x in n[0,0]]
    J=[[(n[key][i]-f[i]*q[key])/Q0 for key in ((1,0),(0,1))] for i in (0,1)]
    return f,J

def norm_mat(A):
    return max(sum(x.mag() for x in row) for row in A)

def inv_mat(A):
    a,b=A[0]
    c,d=A[1]
    det=a*d-b*c
    return [[d/det,-b/det],[-c/det,a/det]]

def matmul(A,B):
    return [[sum((A[i][k]*B[k][j] for k in (0,1)),0) for j in (0,1)] for i in (0,1)]

def interp_polys(nodes,values):
    """Exact rational power coefficients in s for Lagrange interpolation."""
    ans=[[Q(0) for i in nodes] for v in values[0]]
    for j,r in enumerate(nodes):
        basis=[Q(1)]
        for k,s in enumerate(nodes):
            if k==j:continue
            b=[Q(0)]*(len(basis)+1)
            for l,v in enumerate(basis):
                b[l]-=s*v/(r-s)
                b[l+1]+=v/(r-s)
            basis=b
        for col,value in enumerate(values[j]):
            for i,c in enumerate(basis):ans[col][i]+=c*Q(str(value))
    return ans

def seeds(table,lo,hi,cells,order):
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import root
    from collections import defaultdict
    grouped=defaultdict(list)
    for key,c in table.items(): grouped[key[:4]].append((key[4],float(c)))
    nodes=np.linspace(0,1,cells*order+1)
    data=[]
    for Xq in (lo,(lo+hi)/2,hi):
        X=float(Xq)
        co={(*key,0):sum(c*X**j for j,c in cs) for key,cs in grouped.items()}
        def path(z0,withT=False,sample=False):
            y0=np.array([*z0,1.,0.,0.,1.]) if withT else np.array(z0)
            results=[]
            for phase in (0,1):
                def fun(t,y):
                    f,J=eval_f(co,t,y[:2],1.,phase)
                    if not withT:return f
                    return np.r_[f,(np.array(J)@y[2:].reshape(2,2)).ravel()]
                iv=solve_ivp(fun,(0,1),y0,rtol=2.3e-14,atol=2e-15,
                            method='DOP853',t_eval=nodes if sample else None)
                assert iv.success
                y0=iv.y[:,-1]
                if sample:results.append(iv.y.T)
            return (y0,results)
        guess=[.623778977-30.85*(X-.02746),-.20142111-16.92*(X-.02746)]
        sol=root(lambda z:path(z)[0]+z,guess,tol=1e-11)
        assert max(abs(sol.fun))<1e-12
        end,raw=path(sol.x,withT=True,sample=True)
        # The polynomial predictor has the exact anti-boundary condition.
        raw[-1][-1,:2]=-raw[0][0,:2]
        data.append(raw)
        print('seed X',X,'z',sol.x,'trace',-(end[2]+end[5]),flush=True)
    # Every cell is piecewise polynomial in s and lambda; shared nodes agree exactly.
    s_nodes=[Q(-1)+Q(2*j,order) for j in range(order+1)]
    prev=initial=None
    for phase in (0,1):
        for cell in range(cells):
            local=[interp_polys(s_nodes,raw[phase][cell*order:(cell+1)*order+1]) for raw in data]
            paths=[];derivs=[];left=[];right=[]
            for col in range(6):
                pp={};dd={}
                for j in range(order+1):
                    m,c,p=[v[col][j] for v in local]
                    for l,a in enumerate((c,(p-m)/2,(p+m)/2-c)):
                        assert j+l<=DEG
                        pp[j,l]=a
                        if j:dd[j-1,l]=a*j*2*cells
                left.append(tuple(sum(a*(-1)**j for (j,l),a in pp.items() if l==k) for k in range(3)))
                right.append(tuple(sum(a for (j,l),a in pp.items() if l==k) for k in range(3)))
                def exact_poly(coeff):
                    out={};err=0
                    for k,v in coeff.items():
                        q=v*SCALE
                        out[k]=int(q)
                        err+=int(q!=int(q))
                    return Poly(out,err)
                paths.append(exact_poly(pp))
                derivs.append(exact_poly(dd))
            if prev is not None:
                assert left==prev
            else:
                initial=left
                # The first parity reflection identifies a distinct mixed orbit.
                assert left[0][0]-abs(left[0][1])-abs(left[0][2])>Q("0.62")+Q(1,10**7)
                assert left[2:]==[(Q(1),Q(0),Q(0)),(Q(0),Q(0),Q(0)),
                                  (Q(0),Q(0),Q(0)),(Q(1),Q(0),Q(0))]
            prev=right
            if phase==1 and cell==cells-1:
                assert all(tuple(-x for x in a)==b for a,b in zip(initial[:2],right[:2]))
            yield phase,cell,paths,derivs

def hessian_bound(table,t,z,X,phase):
    G,q,n=parts(table,t,z,X,phase,degree=2)
    G=G.enclosure()
    q={k:v.enclosure() for k,v in q.items()}
    n={k:[a.enclosure() for a in v] for k,v in n.items()}
    d=q[0,0]
    assert d.lo>0 and G.hi<0
    F=[x/d for x in n[0,0]]
    first=((1,0),(0,1))
    J=[[(n[key][i]-F[i]*q[key])/d for key in first] for i in (0,1)]
    return max(sum(((n[a[0]+b[0],a[1]+b[1]][i]-F[i]*q[a[0]+b[0],a[1]+b[1]]-J[i][j]*q[b]-J[i][k]*q[a])/d).mag() for j,a in enumerate(first) for k,b in enumerate(first)) for i in (0,1))

def verify(table,lo,hi,cells,order,radius):
    mid=(lo+hi)/2;diam=(hi-lo)/2
    S=Poly({(1,0):SCALE});L=Poly({(0,1):SCALE})
    X=poly(mid)+diam*L
    R0=R1=Mt=Mi=Hmax=Q(0)
    prior_center=(Q(".62377897703618979"),Q("-.20142110957685871"))
    prior_error=None
    trace_approx=None
    Mclose=None
    gupper=None
    dlower=None
    for phase,cell,paths,derivs in seeds(table,lo,hi,cells,order):
        t=poly(Q(2*cell+1,2*cells))+Q(1,2*cells)*S
        z=paths[:2]
        zp=derivs[:2]
        T=[paths[2:4],paths[4:6]]
        Tp=[derivs[2:4],derivs[4:6]]
        G,q,n=parts(table,t,z,X,phase)
        Q0=q[0,0]
        d=Q0.enclosure()
        assert d.lo>0 and G.enclosure().hi<0
        from_scale=lambda x:Q(x,1<<384)
        den=from_scale(d.lo)
        min_g=from_scale(G.enclosure().hi)
        gupper=min_g if gupper is None else max(gupper,min_g)
        dlower=den if dlower is None else min(dlower,den)
        # Exact polynomial residual of z' = N/Q.
        zres=[Q0*zp[i]-n[0,0][i] for i in (0,1)]
        R0=max(R0,max(p.enclosure().mag()/den for p in zres))
        if phase==0 and cell==0:
            first=[]
            for p in z:
                # t=0 corresponds to s=-1, and the upper parameter endpoint is lambda=1.
                a=sum((-1)**i*v for (i,j),v in p.coeff.items())
                first.append(I(Q(a-p.err,SCALE),Q(a+p.err,SCALE)))
            prior_error=max((a-I(b)).mag() for a,b in zip(first,prior_center))
        # Exact polynomial residual of T' = F_z T.
        Jn=[[(n[key][i]*Q0-n[0,0][i]*q[key]) for key in ((1,0),(0,1))] for i in (0,1)]
        B=matmul(Jn,T)
        err=[[((Q0*Q0*Tp[i][j]-B[i][j]).enclosure().mag()/den**2) for j in (0,1)] for i in (0,1)]
        R1=max(R1,max(sum(row) for row in err))
        Ti=[[x.enclosure() for x in row] for row in T]
        Mt=max(Mt,norm_mat(Ti));Mi=max(Mi,norm_mat(inv_mat(Ti)))
        # Bound F_z variation on entire correction ball around this predictor.
        Hmax=max(Hmax,hessian_bound(table,t,[Poly(x.coeff,x.err+math.ceil(radius*SCALE)) for x in z],X,phase))
        if phase==1 and cell==cells-1:
            # T(end) polynomial obtained by exact evaluation at s=1, with lambda free.
            Tend=[[p.time_one().enclosure() for p in row] for row in T]
            trace_approx=-Tend[0][0]-Tend[1][1]
            Mclose=norm_mat(matmul(inv_mat([[Tend[i][j]+I(int(i==j)) for j in (0,1)] for i in (0,1)]),Tend))
        if cell%16==0:
            print('cell',phase,cell,'R0',float(R0),'R1',float(R1),'H',float(Hmax),'T',float(Mt),'inv',float(Mi),flush=True)
    C=2*Mt*Mi*(1+Mclose)
    gap=R1*Mi+Hmax*radius
    contraction=C*gap
    disp=C*R0
    # Exact fundamental T_exact = T_a B where B'=T_a^-1 (F_z-A_a) T_a B.
    # ||B(2)-I|| <= exp(2 Mt Mi gap)-1 <= r/(1-r) for 0<=r<1.
    rate=2*Mt*Mi*gap
    assert rate<1
    trace_err=2*Mt*rate/(1-rate)
    full_trace=trace_approx+I(-trace_err,trace_err)
    print('bounds',*[float(a) for a in (R0,R1,Hmax,Mt,Mi,Mclose,C,disp,contraction,trace_err,gupper,dlower)],flush=True)
    if (lo,hi,cells,order,radius)==(Q("0.027455373"),Q("0.02746"),64,8,Q("1e-7")):
        assert R0<Q("1.245e-9") and R1<Q("3.075e-8") and Hmax<Q(134)
        assert Mt<Q("2.968") and Mi<Q("3.193") and Mclose<Q("0.854")
        assert C<Q("35.106") and disp<Q("4.371e-8") and contraction<Q("0.000474")
        assert trace_err<Q("0.001516")
        assert full_trace.lo>I("-1.393831").hi and full_trace.hi<I("-1.390547").lo
    print('trace approx',trace_approx,'full',full_trace,'radius',float(radius),flush=True)
    assert disp+contraction*radius<radius
    assert contraction<1
    # The previous endpoint root lies inside the new trajectory tube throughout:
    # on its first-exit interval use variation of constants relative to T_a.
    if hi==Q('0.02746'):
        prior_tube=Mt*(prior_error+Q(1,10**9)+2*Mi*(R0+gap*radius))
        print('upper endpoint previous-orbit tube bound',float(prior_tube),flush=True)
        assert prior_tube<radius
    assert full_trace.lo>I('-1.4').hi and full_trace.hi<I('-1.38').lo
    return full_trace

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--first',type=Path,default=ROOT/'radiation-first-plane-trapping/ch39-radiation-first-plane-trapping.py')
    p.add_argument('--two',type=Path,default=ROOT/'radiation-two-standing-drift/ch39-radiation-two-standing-drift.py')
    p.add_argument('--cells',type=int,default=64)
    p.add_argument('--order',type=int,default=8)
    p.add_argument('--lo',default='0.027455373')
    p.add_argument('--hi',default='0.02746')
    p.add_argument('--radius',default='1e-7')
    a=p.parse_args()
    table=load(a.first,a.two)
    start=time.time()
    verify(table,Q(a.lo),Q(a.hi),a.cells,a.order,Q(a.radius))
    print('PASS seconds',time.time()-start)
