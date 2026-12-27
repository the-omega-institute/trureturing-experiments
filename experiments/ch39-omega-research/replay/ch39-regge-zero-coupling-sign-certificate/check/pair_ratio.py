"""Second implementation (numpy) of the base weight w0 and of the ratio X of Proposition 10.

Written from the definitions, not translated from the C++ program: Cayley-Menger determinants for volume and
angles, normalisations by quadrature, all intervals by bisection.  Vertex labels A=0 P=1 B=2 Q=3 R=4,
edge order 01 02 03 04 12 13 14 23 24 34, i.e. AP AB AQ AR PB PQ PR BQ BR QR.
"""
import numpy as np
P=[(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]   # A=0 P=1 B=2 Q=3 R=4
IDX={}
for k,(a,b) in enumerate(P): IDX[a,b]=IDX[b,a]=k
DEL=np.array([np.pi/3 if (b-a)%5 in (1,4) else np.pi/2 for a,b in P])
gx,gw=np.polynomial.legendre.leggauss(24)
def regge(q):
    n=len(q); M=np.ones((n,6,6)); M[:,0,0]=0
    for i in range(5):
        for j in range(5): M[:,i+1,j+1]=0 if i==j else q[:,IDX[i,j]]
    ev=np.linalg.det(M); D=-ev/16; good=D>1e-12*q.max(1)**4; M[~good]=np.eye(6); I=np.linalg.inv(M); F=np.zeros(n)
    for k,(a,b) in enumerate(P):
        den=I[:,a+1,a+1]*I[:,b+1,b+1]; c=I[:,a+1,b+1]/np.sqrt(np.abs(den)); good&=(I[:,a+1,a+1]<0)&(I[:,b+1,b+1]<0); t=[v for v in range(5) if v not in (a,b)]; x,y,z=q[:,IDX[t[0],t[1]]],q[:,IDX[t[0],t[2]]],q[:,IDX[t[1],t[2]]]; A2=(2*(x*y+y*z+z*x)-x*x-y*y-z*z)/16; good&=A2>0; F+=np.sqrt(np.maximum(A2,0))*(DEL[k]-np.arccos(np.clip(c,-1,1)))
    return np.where(good,D,-1),F
def logf(q,lam):   # log of f = W^6 , -inf outside of the cone
    D,F=regge(q); ok=(D>0)&(16*D>=q.max(1)**4); return np.where(ok,6*(-np.sqrt(np.maximum(D,0))/24+lam*F),-np.inf)
class Tri:   # triangle P Q R from q_PQ , q_PR , q_QR
    def __init__(s,a,b,c): s.a,s.b,s.c=a,b,c; s.t=(2*(a*b+b*c+c*a)-a*a-b*b-c*c)/4   # (2 area)^2
def spokeaxis(T,which,d1,d2):  # apex with squared distances d1 , d2 to the ends of its axis (PR for A , PQ for B) ; third vertex (Q or R) at distance s from the axis
    ax,o1,o2=(T.b,T.a,T.c) if which==0 else (T.a,T.b,T.c); l=np.sqrt(ax); u=(ax+d1-d2)/(2*l); v=(ax+o1-o2)/(2*l); rho2=d1-u*u; s2=T.t/ax; return (u-v)**2+rho2+s2,rho2,s2   # l = c - 2 rho s cos(phi)
def hgt(ax,l): c,rho2,s2=ax; return rho2-(l-c)**2/(4*s2)
def interval(G,lo,hi,mid):   # positivity interval of a concave function that is positive at mid
    A,B,C,E=lo.copy(),mid.copy(),mid.copy(),hi.copy()
    for _ in range(50):
        m=.5*(A+B); s=G(m)>0; B=np.where(s,m,B); A=np.where(s,A,m); m=.5*(C+E); s=G(m)>0; C=np.where(s,m,C); E=np.where(s,E,m)
    return B,C
class Spoke:  # density proportional to Lt^2(l) = 16 r_opp^2 r^2(l) - max(Q8,l)^4/t
    def __init__(s,ax,r2o,Q8,t,l0=None):
        s.ax,s.r2o,s.Q8,s.t=ax,r2o,Q8,t; c,rho2,s2=ax; w=2*np.sqrt(np.maximum(rho2*s2,0)); G=s.L2
        if l0 is None:   # maximiser of the concave function by golden section
            a,b=c-w,c+w
            for _ in range(60):
                x,y=b-.6180339887*(b-a),a+.6180339887*(b-a); m=G(x)>G(y); a,b=np.where(m,a,x),np.where(m,y,b)
            l0=.5*(a+b)
        s.ok=(G(l0)>0)&(rho2>0)&(r2o>0); s.lo,s.hi=interval(G,c-w,c+w,l0); cut=np.clip(Q8,s.lo,s.hi); s.N=0; s.M=np.maximum(G(l0),1e-300)*1.0000001; s.mode=l0
        for x0,x1 in ((s.lo,cut),(cut,s.hi)):
            for g,wt in zip(gx,gw): s.N=s.N+wt*G(x0+(x1-x0)*(g+1)/2)*(x1-x0)/2
    def L2(s,l): return 16*s.r2o*hgt(s.ax,l)-np.maximum(s.Q8,l)**4/s.t
    def dens(s,l): return s.L2(l)/s.N
    def draw(s,rng):
        out=np.array(s.lo); todo=np.where(s.ok)[0]
        while len(todo):
            l=s.lo[todo]+(s.hi[todo]-s.lo[todo])*rng.random(len(todo)); y=16*s.r2o[todo]*(s.ax[1][todo]-(l-s.ax[0][todo])**2/(4*s.ax[2][todo]))-np.maximum(s.Q8[todo],l)**4/s.t[todo]; acc=rng.random(len(todo))*s.G0[todo]<y; out[todo[acc]]=l[acc]; todo=todo[~acc]
        return out
    @property
    def G0(s): return np.maximum(16*s.r2o*s.ax[1]-s.Q8**4/s.t,1e-300)
def plane(T,dP,dQ,dR): l=np.sqrt(T.a); rx=(T.a+T.b-T.c)/(2*l); ry=np.sqrt(T.t/T.a); x=(T.a+dP-dQ)/(2*l); y=(dP-dR+rx**2+ry**2-2*x*rx)/(2*ry); return x,y,dP-x*x-y*y
class Link:  # admissible interval of l = |AB|^2 : 4 sqrt(t) p sqrt(1-((l-c)/2p)^2) >= max(Q9,l)^2
    def __init__(s,T,a,b,Q9):
        s.p=np.sqrt(np.maximum(a[2]*b[2],0)); s.c=(a[0]-b[0])**2+(a[1]-b[1])**2+a[2]+b[2]; s.L2=16*a[2]*b[2]-Q9**4/T.t; s.ok=(a[2]>0)&(b[2]>0)&(s.L2>0); K=4*np.sqrt(T.t)*s.p; pp=np.maximum(s.p,1e-300); G=lambda l: K*np.sqrt(np.maximum(1-((l-s.c)/(2*pp))**2,0))-np.maximum(Q9,l)**2
        A,B=s.c-2*s.p,s.c+2*s.p
        for _ in range(60): x,y=B-.6180339887*(B-A),A+.6180339887*(B-A); m=G(x)>G(y); A,B=np.where(m,A,x),np.where(m,y,B)
        l0=.5*(A+B); s.ok&=G(l0)>0; s.lo,s.hi=interval(G,s.c-2*s.p,s.c+2*s.p,l0); s.len=np.maximum(s.hi-s.lo,1e-300)
mx=lambda *a: np.maximum.reduce(a)
def logw0(q,lam):
    T=Tri(q[:,5],q[:,6],q[:,9]); lf=logf(q,lam); i=np.where(np.isfinite(lf))[0]; out=np.full(len(q),-np.inf); q=q[i]; T=Tri(q[:,5],q[:,6],q[:,9]); a=plane(T,q[:,0],q[:,2],q[:,3]); b=plane(T,q[:,4],q[:,7],q[:,8]); Q7=mx(q[:,5],q[:,6],q[:,9],q[:,0],q[:,3],q[:,4],q[:,7])
    L=Link(T,a,b,mx(Q7,q[:,2],q[:,8])); A=Spoke(spokeaxis(T,0,q[:,0],q[:,3]),b[2],mx(Q7,q[:,8]),T.t,q[:,2]); B=Spoke(spokeaxis(T,1,q[:,4],q[:,7]),a[2],mx(Q7,q[:,2]),T.t,q[:,8]); assert (L.ok&A.ok&B.ok).all() and ((q[:,1]>=L.lo-1e-9)&(q[:,1]<=L.hi+1e-9)).all(); out[i]=4*lf[i]+3*np.log(L.len)+np.log(A.N)+np.log(B.N)-2*np.log(L.L2); return out
def ratioX(z,zp,lam,rng):   # one fill-in for every pair ; returns X and the largest deviation of the geometric-mean identity
    n=len(z); base=[z,zp]; T=[Tri(b[:,5],b[:,6],b[:,9]) for b in base]; sA=[(b[:,0],b[:,3]) for b in base]; sB=[(b[:,4],b[:,7]) for b in base]; ok=np.ones(n,bool); lA=[[None]*2 for _ in range(2)]; lB=[[None]*2 for _ in range(2)]; lt=np.zeros((2,2,2,n)); LL=np.zeros((2,2,2,n)); ga=np.zeros((2,2,2,n)); gb=np.zeros((2,2,2,n)); lf=np.zeros((2,2,2,n))
    err=np.seterr(all='ignore')
    for r in range(2):
        o=1-r; t=T[r]; QT=mx(t.a,t.b,t.c); lA[r][r]=base[r][:,2]; lB[r][r]=base[r][:,8]; axA=[spokeaxis(t,0,*sA[i]) for i in range(2)]; axB=[spokeaxis(t,1,*sB[j]) for j in range(2)]; Q7=lambda i,j: mx(QT,*sA[i],*sB[j])
        s=Spoke(axA[o],hgt(axB[r],lB[r][r]),mx(Q7(o,r),lB[r][r]),t.t); ok&=s.ok; lA[r][o]=s.draw(rng); s=Spoke(axB[o],hgt(axA[r],lA[r][r]),mx(Q7(r,o),lA[r][r]),t.t); ok&=s.ok; lB[r][o]=s.draw(rng)
        for i in range(2):
            for j in range(2):
                a=plane(t,sA[i][0],lA[r][i],sA[i][1]); b=plane(t,sB[j][0],sB[j][1],lB[r][j]); L=Link(t,a,b,mx(Q7(i,j),lA[r][i],lB[r][j])); ok&=L.ok; l=base[r][:,1] if (i==r and j==r) else L.lo+L.len*rng.random(n); LL[r,i,j]=np.log(L.len)
                s=Spoke(axA[i],b[2],mx(Q7(i,j),lB[r][j]),t.t); d=s.dens(lA[r][i]); ok&=s.ok&(d>0); ga[r,i,j]=np.log(np.maximum(d,1e-300)); s=Spoke(axB[j],a[2],mx(Q7(i,j),lA[r][i]),t.t); d=s.dens(lB[r][j]); ok&=s.ok&(d>0); gb[r,i,j]=np.log(np.maximum(d,1e-300))
                q=np.stack([sA[i][0],l,lA[r][i],sA[i][1],sB[j][0],t.a,t.b,sB[j][1],lB[r][j],t.c],1); q=np.where(ok[:,None],q,1.0); lf[r,i,j]=logf(q,lam)
    ok&=np.isfinite(lf).all((0,1,2)); np.seterr(**err)
    for r in range(2):
        for i in range(2):
            for j in range(2): lt[r,i,j]=4*lf[r,i,j]+4*LL[r,i,j]-LL[r].sum((0,1))-ga[r,i,j]-gb[r,i,j]+ga[r,1-i,j]+gb[r,i,1-j]
    X=np.zeros(n); t4=np.stack([lt[0,i,j]+lt[1,1-i,1-j] for i in range(2) for j in range(2)])[:,ok]; lp=lf.sum((0,1,2))[ok]; m=t4.max(0); X[ok]=np.exp(lp-m)/np.exp(t4-m).mean(0); return X,(np.abs(t4.mean(0)-lp).max() if ok.any() else 0)
if __name__=='__main__':
    import sys
    lam=float(sys.argv[1]); S=np.concatenate([np.fromfile(f).reshape(-1,10) for f in sys.argv[3:]]); rng=np.random.default_rng(int(sys.argv[2])); R=[4,1,8,7,0,6,5,3,2,9]; m=rng.random(len(S))<.5; S[m]=S[m][:,R]; S=S[rng.permutation(len(S))]; n=len(S)//2; X,d=ratioX(S[:n],S[n:2*n],lam,rng); print('pairs',n,'mean X %.4e +- %.1e'%(X.mean(),X.std()/n**.5),'max',X.max().round(4),'identity deviation %.1e'%d)
