from jan02_mub_minimal_cone_replay import *
import time,sys,json
def fcompact(p,q,u,e,f,kind):
    if kind==12:
        rr=p**2*u**2;ss=q**2*u**2
        P=p*q*u**2;pp=P**2
        A=3+2*SQ3*(rr+ss)+3*pp
        v=3*(1-pp)**2/(2*(A+(A**2+3*(1-pp)**2).sqrt()))
        d=(2*v).sqrt()
        eps=I(Fraction(2,3))*SQ3*v
        kr=-e*(pp+eps*rr).sqrt()
        kt=-f*(pp+eps*ss).sqrt()
    else:
        # relative small anchor with r=p²u² and largest = 1/u²
        pp=p**2;P=p
        AA=3*u**2+2*SQ3*(pp*u**4+1)+3*pp*u**2
        V=3*(1-pp)**2/(2*(AA+(AA**2+3*(1-pp)**2*u**4).sqrt()))
        d=u*(2*V).sqrt()
        eps=I(Fraction(2,3))*SQ3*V
        kr=-e*(pp+eps*pp*u**4).sqrt()
        kt=-f*(pp+eps).sqrt()
    k=-e*f*P
    m=[k-d,k,k+d]
    x=[(1+a)/2 for a in m]
    da=(kt-kr)/2;db=(kt+kr)/2
    def tri(x,delta):
        y=[x[(i+1)%3]*x[(i+2)%3] for i in range(3)]
        re=y[2]-y[0]-y[1];im=SQ3*delta
        return [C(2*y[0]),C(re,im),C(-2*y[0]-re,-im)]
    L=tri(x,da);N=tri([1-v for v in x],db)
    return m,x,L,[a*b for a,b in zip(L,N)],N
def cgates(p,q,u,sgn,phase=True,mixed_only=False):
    e,f,h=sgn
    m,x,L,T,BL=fcompact(p,q,u,e,f,12)
    n,y,M,U,BM=fcompact(p,q,u,e,h,13)
    o,z,N,V,BN=fcompact(q,p,u,f,h,23)
    for a,b,c in zip(m,n,o):
        if (1-a**2-b**2-c**2+2*a*b*c).negative():return 'Gram'
        if any(v.l>=S or v.h<=-S for v in (a,b,c)):return 'support'
    if not phase:return None
    # For all eight analytic Bargmann imaginary sign branches, compare literal
    # adjacent products to the raw triangle products, up to one common scalar.
    W=[1+a+b+c for a,b,c in zip(m,n,o)]
    sd=[(1-a**2-b**2-c**2+2*a*b*c).sqrt() for a,b,c in zip(m,n,o)]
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
        break
    else:return 'mixedBargmann'
    if mixed_only:return None
    w=[c-a*b for a,b,c in zip(m,n,o)]
    R=[a.conj()*b for a,b in zip(T,U)]
    P=prod(R);Q=csum([a*b for a,b in zip(R,w)])
    if (P.conj()*Q**3).i.nz():return 'I'
    B=[a*c*b.conj() for a,b,c in zip(L,M,N)]
    BP=prod(B);BQ=csum([a*(1+b+c+d) for a,b,c,d in zip(B,m,n,o)])
    if (BP.conj()*BQ**3).i.nz():return 'BARG'
    ell=[a*(1-a)*b*(1-b) for a,b in zip(x,y)]
    lam2=256*ell[1]*ell[2];D=prod(ell)
    # Every actual corrected adjacent product has fixed cube. Pair-circle real projection
    # gives two explicit possibilities, even when Q=0.
    normden=lam2**3*D
    d=[16*ell[i]-w[i]**2 for i in range(3)]
    if any(a.h<0 for a in d):return 'rowMass'
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        B0=(P.conj()*R[k]**3).r
        A=w[i]*w[j];E=d[i]*d[j];L0=ell[i]*ell[j]
        F=1024*B0-normden*A*(A**2+3*E-192*L0)
        G=normden*(3*A**2+E-192*L0)
        if (F**2-E*G**2).nz():return 'pairCube'
        if normden.l>0:
            target=B0/normden
            r=(E.sqrt())
            Xp=(A+r)/16;Xm=(A-r)/16
            if (target-4*Xp**3+3*L0*Xp).nz() and (target-4*Xm**3+3*L0*Xm).nz():return 'pairCubeNorm'
    T0=lam2**2*D*Q.norm()
    Z=[P.conj()*a*Q**2 for a in R]
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        J=T0**2*(w[i]**2*ell[j]+w[j]**2*ell[i])-2*T0*w[i]*w[j]*Z[k].r-16*Z[k].i**2
        if J.nz():return 'J'
    return None
C0=I(I(Fraction("1.2599210498948731647672106072782283505")).l,I(Fraction("1.2599210498948731647672106072782283506")).h)
assert (C0.l**3 < 2*S**3 < C0.h**3)
def fourth_face_gate(p,q,u):
    # scaled shape values X'=u² X, and R'=u² R. P multiplied by u^16.
    t=u**2
    X=C0*(t+SQ3*p**2*t**2)
    Y=C0*(t+SQ3*q**2*t**2)
    Z=C0*(t+SQ3)
    W=X+Y+Z;U=X*Y+X*Z+Y*Z;V=X*Y*Z
    c4=81*U**2-324*V*W+648*W*t**3
    c3=432*U*V-864*U*t**3-1728*W**2*t**3
    c2=5184*U*W*t**3
    c1=(-3072*U**2-1536*V*W)*t**3+3072*W*t**6
    c0=2048*U*V*t**3-4096*U*t**6+1024*W**2*t**6
    R0=I(Fraction(8,3))*Z
    # Constant term strictly positive by #1881 P(8 max C/3)>0, u>0.
    # All remaining shifted coefficients >=0 then no root for R'>R0.
    shifted=[c4,c3+4*c4*R0,c2+3*c3*R0+6*c4*R0**2,c1+2*c2*R0+3*c3*R0**2+4*c4*R0**3]
    return all(v.l>=0 for v in shifted)
def just_domain(p,q,u):
    if p.l>=q.h:return 'order_pq'
    if (q*u**2).l>=S:return 'order_u'
    if (u**2).l>=I(Fraction(28,5)).h:return 'low'
    if (1-p**2-q**2-p**2*q**2*u**4-2*p**2*q**2*u**2).h<=0:return 'Middle'
    return None
def run_compact(depthmax=18,lim=500000,file='compact_mixed_remaining.json'):
    # compactification p=sqrt(r1*r3), q=sqrt(r2*r3), u=1/sqrt(r3)
    initial=[(Fraction(0),Fraction(1)),(Fraction(0),Fraction(1)),(Fraction(0),Fraction(12,5))]
    todo=[(initial,[(1,a,b) for a,b in product((-1,1),repeat=2)],0)]
    count=Counter();bad=[];n=0;maxdepth=0;ts=time.monotonic()
    while todo:
        box,signs,depth=todo.pop();n+=1;maxdepth=max(maxdepth,depth)
        v=[I(I(a).l,I(b).h) for a,b in box]
        g=just_domain(*v)
        rem=[]
        if g:count[g]+=len(signs)
        else:
            for s in signs:
                try:g=cgates(*v,s,phase=depth>=depthmax-1)
                except ValueError:g=None
                if g:count[g]+=1
                else:rem.append(s)
        if rem:
            if depth>=depthmax or n>=lim:
                bad.append((box,rem))
                if n>=lim:break
            else:
                idx=max(range(3),key=lambda j:(box[j][1]-box[j][0])/(initial[j][1]-initial[j][0]))
                a,b=box[idx];m=(a+b)/2
                left=box.copy();right=box.copy();left[idx]=(a,m);right[idx]=(m,b)
                todo.append((right,rem,depth+1));todo.append((left,rem,depth+1))
        if n%10000==0:print(n,'remaining',len(todo),count,'bad',len(bad),'depth',maxdepth,'s',time.monotonic()-ts,flush=True)
    assert not todo, (len(todo),n)
    print('FINAL',n,'maxdepth',maxdepth,'gate counts',count,'unresolved',len(bad),'unresolved sign branches',sum(len(s) for _,s in bad),'s',time.monotonic()-ts,flush=True)
    result=[[[[str(a),str(b)] for a,b in box],s] for box,s in bad]
    with open(file,'w') as f:json.dump(result,f,separators=(',',':'))
    # partition all full-dimensional cells, count exact unresolved measure by sign
    vol=sum(prod([b-a for a,b in box])*len(s) for box,s in bad)
    print('unresolved normalized signed volume',vol/Fraction(12,5)/4, '≈',float(vol/Fraction(12,5)/4))
if __name__=='__main__':run_compact(int(sys.argv[1]) if len(sys.argv)>1 else 18)
