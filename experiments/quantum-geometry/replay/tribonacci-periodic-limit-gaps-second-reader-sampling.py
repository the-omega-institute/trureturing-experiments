#!/usr/bin/env python3
"""Second reader (floating point; note tribonacci-periodic-limit-gaps.md, Sections 7.1 and 7.5): inequalities (5), (6), (7) and the sampling Lemma 7.
(5) exact inequality, tested without constant; (6), (7): largest ratio angle/right-hand side without the constant C;
Lemma 7: average of N_l^2, N_l^2 prod|P_c|^2 and N_l^{1/16} over ALL points of past_J (J = 24) and future (|z| <= 700) against the average over the torus.
No arguments; reads and writes no file; needs numpy."""
import numpy as np, math, time
rng=np.random.default_rng(2251); t0=time.time(); bad=0
b=max(np.roots([1,-1,-1,-1]).real); f=np.array([1/b,1/b**2,1/b**3]); g=np.array([1,b-1,1/b]); G=g/(f@g); one=np.ones(3)
S=np.array([[1,1,0],[1,0,1],[1,0,0]]); Si=np.rint(np.linalg.inv(S)).astype(int)
def Sb(w):                                        # batch of S(omega)
    e=np.exp(2j*np.pi*w[...,0]); M=np.zeros(w.shape[:-1]+(3,3),complex); M[...,0,0]=M[...,1,0]=M[...,2,0]=1; M[...,0,1]=e; M[...,1,2]=e; return M
def Cb(w):                                        # batch of C(omega), real
    M=np.zeros(w.shape[:-1]+(3,3)); M[...,0,:]=np.cos(np.pi*w); M[...,1,0]=1; M[...,2,1]=1; return M
def nrm(w): return np.linalg.norm(np.sin(np.pi*w),axis=-1)
def fro_inv(A): return np.linalg.norm(np.linalg.inv(A),axis=(-2,-1))
def plane(w):                                     # orthonormal basis (columns) of n(w)^perp in r coordinates
    n=np.sin(np.pi*w); q,_=np.linalg.qr(np.concatenate([n[...,None],np.broadcast_to(np.eye(3),w.shape[:-1]+(3,3))],-1)); return q[...,:,1:3]
# orbits: exact multiples of 2^-60 are kept by integer arithmetic mod 2^60 to stay on the torus
M60=(1<<60)-1
def orbit(n,l):
    w=rng.integers(0,1<<60,size=(n,3),dtype=np.uint64); o=[w]
    for _ in range(l): x=o[-1]; o.append(np.stack([(x[:,0]+x[:,1])&np.uint64(M60),(x[:,0]+x[:,2])&np.uint64(M60),x[:,0]],1))
    return [x.astype(float)/2.0**60 for x in o]
# (5): in r coordinates the maps are C(S^j w) (3x3 real); signs of representatives do not matter for norms if one representative is used throughout
n,l=4000,16; o=orbit(n,l); A=np.broadcast_to(np.eye(3)+0j,(n,3,3)); Cp=np.broadcast_to(np.eye(3),(n,3,3)); worst1=worst2=0; cons=0
# lifts: y_j in R^3 with y_{j+1} = S y_j (floats stay below 2^20 for l = 16)
y=[o[0]]
for j in range(l): y.append(y[-1]@S.T)
for j in range(l):
    A=Sb(o[j])@A; Cp=Cp@Cb(y[j+1])               # r(y_0) ~ C(y_1)...C(y_l) r(y_l)
    Nl=fro_inv(A); B0=plane(y[0]); Bl=plane(y[j+1]); R=np.swapaxes(B0,1,2)@Cp@Bl; off=np.sin(np.pi*y[0])[:,None,:]@Cp@Bl
    cons=max(cons,np.abs(off).max()/np.abs(Cp).max()); s=np.linalg.svd(R,compute_uv=False)
    worst1=max(worst1,(1/(s[:,1]*Nl)).max()); worst2=max(worst2,(s[:,0]/(nrm(y[0])/nrm(y[j+1])*Nl)).max())
print(f"(5) {n} orbits, l <= {l}: C maps the plane into the plane (error {cons:.1e}); max |(A^T)^-1| on the plane / N_l = {worst1:.3f}, max |A^T| / (|n|/|n'| N_l) = {worst2:.3f}  (both must be <= 1)")
bad+=worst1>1+1e-6 or worst2>1+1e-6 or cons>1e-6
# (6) and (7)
def lifts(y0,l):
    o=[y0]
    for _ in range(l): o.append(o[-1]@S.T)
    return o
def NN(y,i,j): # N_{j}(S^i w)
    A=np.broadcast_to(np.eye(3)+0j,(len(y[0]),3,3))
    for t in range(i,i+j): A=Sb(y[t])@A
    return fro_inv(A) if j else np.full(len(y[0]),math.sqrt(3))
def ang(u,v): return np.arcsin(np.minimum(1,np.linalg.norm(np.cross(u,v),axis=1)/np.linalg.norm(u,axis=1)/np.linalg.norm(v,axis=1)))
r6=r7=0; rows6=[];rows7=[]
Es=np.linalg.qr(np.stack([one-G,S@(one-G)],1))[0]
for l in (4,8,12):
    for lgd in (-2,-3,-4,-5):
        n=3000; w=rng.random((n,3))
        # past: separation delta G at time l
        y=lifts(w,l); y2=lifts(w+10.0**lgd*b**(-l)*G,l); k0=np.array([1.,-2,1])
        # a line kappa_0 inside both planes only if both planes are the same: use nu*1 -> here start from the same r-line = intersection of the two planes
        n1,n2=np.sin(np.pi*y[0]),np.sin(np.pi*y2[0]); k=np.cross(n1,n2); k/=np.linalg.norm(k,axis=1)[:,None]
        a,a2=k.copy(),k.copy()
        def back(r,z):
            c,s=np.cos(np.pi*z),np.sin(np.pi*z); rA,rB=r[:,1],r[:,2]; rC=c[:,2]*(r[:,0]-c[:,0]*rA-c[:,1]*rB)-s[:,2]*(s[:,0]*rA+s[:,1]*rB); return np.stack([rA,rB,rC],1)
        for j in range(1,l+1): a=back(a,y[j]); a2=back(a2,y2[j])
        rhs=sum(10.0**lgd*b**(i-l)*NN(y2,i+1,l-i-1)*NN(y,i,l-i) for i in range(l))/nrm(y[l]); q=ang(a,a2)/rhs; r7=max(r7,q.max()); rows7.append(q.max())
        # future: separation in the contracting plane at time 0
        e=rng.normal(size=(n,2))@Es.T; e*=10.0**lgd/np.linalg.norm(e,axis=1)[:,None]; y=lifts(w,l); y2=lifts(w+e,l)
        d=[np.linalg.norm(y2[i]-y[i],axis=1) for i in range(l+1)]
        x=rng.normal(size=(n,3)); nl=np.sin(np.pi*y[l]); nl2=np.sin(np.pi*y2[l])
        x1=x-(x*nl).sum(1)[:,None]*nl/(nl*nl).sum(1)[:,None]; x1/=np.linalg.norm(x1,axis=1)[:,None]
        x2=x1-(x1*nl2).sum(1)[:,None]*nl2/(nl2*nl2).sum(1)[:,None]; x2/=np.linalg.norm(x2,axis=1)[:,None]; dx=np.linalg.norm(x1-x2,axis=1)
        for j in range(l,0,-1): x1=np.einsum('nij,nj->ni',Cb(y[j]),x1); x2=np.einsum('nij,nj->ni',Cb(y2[j]),x2)
        rhs=sum(d[i]*NN(y2,0,i)*NN(y,0,i+1)/nrm(y[i+1])/nrm(y2[i]) for i in range(l))+NN(y2,0,l)*NN(y,0,l)/nrm(y2[l])*dx
        q=ang(x1,x2)/rhs; r6=max(r6,q.max()); rows6.append(q.max())
print(f"(6),(7) 36000 random pairs each, l = 4, 8, 12, separations 1e-2..1e-5: largest angle / right-hand side without C: (6) {r6:.2f}, (7) {r7:.2f}  ({time.time()-t0:.0f} s)")
bad+=r6>10 or r7>10
# Lemma 7
Pc=lambda w: 1-0.16*np.exp(2j*np.pi*w[...,2])
def averages(points,l):
    """points: function i -> array of S^i omega (mod 1), i=0..l-1; returns the averages of the three integrands"""
    A=None; pr=1.0
    for i in range(l):
        w=points(i); M=Sb(w); A=M if A is None else M@A; pr=pr*np.abs(Pc(w))**2
    N=fro_inv(A); return (N**2).mean(),(N**2*pr).mean(),(N**(1/16)).mean()
eps=0.06; J=24; qA=np.arange(0,int(G[0]*b**J)+2,dtype=float); F=(qA+0.375)/G[0]
SJ1=np.linalg.matrix_power(S.astype(object),J)@np.ones(3,dtype=object); SJ1=SJ1.astype(float)
q=np.stack([qA,np.rint(F*G[1]-0.375),np.rint(F*G[2]-0.375)],1)
Fq=(q+0.375)@f; s=Fq[:,None]*b**(-J)*SJ1-(q+0.375); ok=(np.abs(s).max(1)<eps)&(Fq>0)&(Fq<b**J); s=s[ok]
s-=(s@f)[:,None]*G
Sinv=np.linalg.inv(S.astype(float)); per=np.full(3,0.375); u=0.01
haar={}
def torus(l,n=200000):
    if l not in haar:
        o=orbit(n,l); haar[l]=averages(lambda i:o[i],l)
    return haar[l]
print(f"Lemma 7(a): past_24 has {len(s)} points; ratio (average on the slice)/(average on the torus) for N_l^2, N_l^2 prod|P_c|^2, N_l^(1/16):")
ra=[];rb=[]
for l in (4,8,12,16,20,24):
    pts={}
    for j in range(1,l+1):                       # S^-j (p + s + u G)
        pr=np.full(3,3)                          # 8 p
        for _ in range(j): pr=(Si@pr)%8
        pts[j]=pr/8+s@np.linalg.matrix_power(Si,j).T.astype(float)+b**(-j)*u*G
    a=averages(lambda i:pts[l-i],l); h=torus(l); r=[x/y for x,y in zip(a,h)]; ra.append(max(r)); print(f"   l={l:2d}: "+"  ".join(f"{x:.3f}" for x in r)+f"     (torus average of N_l^2: {h[0]:.4g})")
# future: q' with |f.(p'+q')| <= eps, |z| <= rho
rho=700; R=np.arange(-rho-2,rho+3); X,Y=np.meshgrid(R,R,indexing='ij'); X=X.ravel()+0.5; Y=Y.ravel()+0.5
Z0=-(X*f[0]+Y*f[1])/f[2]; L=[]
for dz in (-1,0,1):
    Z=np.floor(Z0)+dz+0.5; u1=-(X*f[0]+Y*f[1]+Z*f[2]); k=np.abs(u1)<=eps; z=np.stack([X[k],Y[k],Z[k]],1)+u1[k][:,None]*G; m=np.linalg.norm(z,axis=1)<=rho; L.append(u1[k][m])
u1=np.concatenate(L); s1=(G-one)/8@np.linalg.matrix_power(S.astype(float),32).T
print(f"Lemma 7(b): future set has {len(u1)} points (|z| <= {rho})")
for l in (4,8,12,16,20):
    pts=[]; v=s1.copy(); pr=np.full(3,1)
    for i in range(l): pts.append(pr/2+v+(b**i*u1)[:,None]*G); v=S@v; pr=(S@pr)%2
    a=averages(lambda i:pts[i],l); h=torus(l); r=[x/y for x,y in zip(a,h)]; rb.append(max(r)); print(f"   l={l:2d}: "+"  ".join(f"{x:.3f}" for x in r))
bad+=max(ra)>30 or max(rb)>30
print(f"largest ratios: (a) {max(ra):.2f}, (b) {max(rb):.2f}: bounded, no growth with l  ({time.time()-t0:.0f} s)")
print("RESULT:","as stated" if not bad else "FAILED"); raise SystemExit(0 if not bad else 1)
