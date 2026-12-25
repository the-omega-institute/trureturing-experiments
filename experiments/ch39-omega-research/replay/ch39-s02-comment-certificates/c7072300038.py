"""Minimax 19-wide time average across the entire energy window. python-flint 0.9."""
from flint import arb,arb_mat as Mat,arb_series,ctx
from itertools import combinations
from math import factorial
ctx.prec=256
def cosine(s):return (-s*s+2*s+3-3/(s+1))/2
def levels(s):
    x=cosine(s);r=(-1+(25+16*x).sqrt())/2;d=((1-s)**2+8*x/s).sqrt()
    return [-1-r,(1-s-d)/2,s*0-1,(1-s+d)/2,r,s]
def energy(s):return (1-(25+16*cosine(s)).sqrt())/2-2*s
def bi(f,a,b):
    assert f(a)<0<f(b)
    for _ in range(200):
        m=(a+b)/2
        if f(m)<0:a=m
        elif f(m)>0:b=m
        else:break
    return a.union(b)
center=bi(lambda s:4*s**5+8*s**4-23*s**3-88*s**2-98*s-40,arb(3),arb('3.2'))
cut=energy(center)+arb('.0001')
ends=[bi(lambda s:cut-energy(s),arb('3.084'),center),bi(lambda s:energy(s)-cut,center,arb('3.103'))]
def gap(p,s):
    v=levels(s);return v[p[1]]-v[p[0]]
pairs=list(combinations(range(6),2))
for k in range(32):
    a,b=ends
    s=a+(b-a)*arb(k).union(arb(k+1))/32
    ss=arb_series([s,1],prec=2)
    for p in pairs:
        rate=gap(p,ss)[1]
        assert (gap(p,b)-gap(p,a))*rate>0
# DESC lists the active constraints: gaps use zero-based indices, endpoint
# 0 or 1, or -1 for a stationary point in the interior of a band.
desc = [((0, 1), 0), ((0, 1), 1), ((2, 3), 1), ((1, 2), 1), ((0, 2), 1), ((4, 5), -1), ((1, 3), 0), ((0, 3), 1), ((2, 4), 1), ((3, 5), 0), ((3, 5), 1), ((1, 4), 0), ((0, 4), -1), ((2, 5), 1), ((1, 5), 0), ((1, 5), 1), ((0, 5), 0), ((0, 5), 1)]
sign = [-1, 1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, -1, 1]
seed = list(map(arb, ['1.0618540342858147', '1.9820143004565183', '2.9440029232167153', '3.950878653577432', '5.029127334478668', '5.812486058686352', '6.968587971395554', '7.949160830790438', '0.08431376211320886', '0.19588431179748714', '0.1149030943393266', '0.16981109559673133', '0.126225908267601', '0.08898979450060324', '0.07968900713118755', '0.060415918832839983', '0.0445682240092916', '0.0351988834117227', '0.003417122076636576', '1.6133023163685771', '3.989438960824708'] ))
inside=[j for j,(_,k) in enumerate(desc) if k<0]
def decode(y):
    t=[arb(0)]+y[:8]+[arb('9.5')];w=y[8:18]
    f=[gap(p,ends[k]) if k>=0 else y[19+inside.index(j)] for j,(p,k) in enumerate(desc)]
    return t,w,f
def sys(y):
    t,w,f=decode(y);n=len(y)
    F=[];J=Mat(n,n)
    for j,g in enumerate(f):
        sc=[(g*v).sin_cos() for v in t]
        sin=[v[0] for v in sc];cos=[v[1] for v in sc]
        F.append(sum(a*b for a,b in zip(cos,w))-sign[j]*y[18])
        for i in range(8):J[j,i]=-g*sin[i+1]*w[i+1]
        for i in range(10):J[j,8+i]=cos[i]
        J[j,18]=-sign[j]
        if j in inside:
            k=19+inside.index(j)
            Fk=sum(a*b*c for a,b,c in zip(sin,t,w))
            J[j,k]=-Fk
            for i in range(8):J[k,i]=(sin[i+1]+g*t[i+1]*cos[i+1])*w[i+1]
            for i in range(10):J[k,8+i]=sin[i]*t[i]
            J[k,k]=sum(a*b*b*c for a,b,c in zip(cos,t,w))
    F+=[sum(w)-1]
    for i in range(10):J[18,8+i]=1
    for j in inside:F.append(sum((f[j]*a).sin()*a*b for a,b in zip(t,w)))
    return Mat([[v] for v in F]),J
def norm(A):return max(sum(abs(v) for v in row).upper() for row in A.tolist())
def eye(n):return Mat([[int(i==j) for j in range(n)] for i in range(n)])
y=seed[:]
for _ in range(6):
    F,J=sys(y);y=[(a-b).mid() for a,b in zip(y,J.solve(F).entries())]
F,J=sys(y);Y=Mat([[v.mid() for v in row] for row in J.inv().tolist()])
radius=arb('1e-38');box=[a+arb(0,radius) for a in y]
_,K=sys(box);L=norm(eye(len(y))-Y*K)
assert L<1 and norm(Y*F)+L*radius<radius
t,w,f=decode(box);e=box[18]
assert all(v>0 for v in w) and all(a<b for a,b in zip(t,t[1:])) and e>0
for j in inside:
    ends_f=sorted([gap(desc[j][0],s) for s in ends],key=float)
    assert ends_f[0]<f[j]<ends_f[1]
C=Mat([[(g*a).cos() for a in t] for g in f])
S=Mat([[(g*a).sin() for a in t[1:]] for g in f])
assert abs((C.transpose()*C).det())>0 and abs((S.transpose()*S).det())>0
D=Mat([[(a*g).cos() for g in f]+[-1] for a in t]+
      [[-g*(a*g).sin() for g in f]+[0] for a in t[1:-1]]+[sign+[0]])
d=D.solve(Mat([[0]]*18+[[1]])).entries();coef=d[:-1]
assert all(v*sgn>0 for v,sgn in zip(coef,sign))
# The dual constant equals e exactly after averaging the ten equations in t
# against w and substituting the eighteen primal contact equations.
assert d[-1].overlaps(e)
def positive(freq,weights,constant,l,r,contacts):
    # On [l,r], h=constant+sum(weights[j] cos(freq[j] x)). An endpoint
    # contact is either simple (inward slope) or even ('double').
    def value(x,k):
        trig=lambda z: z.sin() if k%2 else z.cos()
        return int(k==0)*constant+(-1)**((k+1)//2)*sum(w*g**k*trig(g*x) for g,w in zip(freq,weights))
    def verify(a,b,k,sgn):
        stack=[(a,b)]
        while stack:
            lo,hi=stack.pop()
            mid=(lo+hi).mid()/2
            h=max(abs(mid-lo).upper(),abs(hi-mid).upper())
            val=sgn*value(mid,k)
            if val<=0 and h<arb('1e-12'):return False
            rem=sum(abs(w)*abs(g)**(k+8) for g,w in zip(freq,weights))*h**8/factorial(8)
            err=sum(abs(value(mid,k+i))*h**i/factorial(i) for i in range(1,8))
            if val>err+rem:continue
            if h<arb('1e-13'):return False
            stack.extend([(lo,mid),(mid,hi)])
        return True
    cursor=l.lower()
    contacts=sorted(contacts,key=lambda p:float(p[0]))
    for i,(v,role) in enumerate(contacts):
        prev=contacts[i-1][0] if i else l
        nxt=contacts[i+1][0] if i+1<len(contacts) else r
        rad=arb('.04')
        if role not in ('left','left-double'):rad=min(rad,((v-prev)/4).lower())
        if role!='right':rad=min(rad,((nxt-v)/4).lower())
        assert rad>0
        while True:
            a=l.lower() if role in ('left','left-double') else (v.lower()-rad).mid()
            b=r.upper() if role=='right' else (v.upper()+rad).mid()
            if verify(a,b,2 if role in ('double','left-double') else 1,-1 if role=='right' else 1):break
            rad/=2
            assert rad>arb('1e-10')
        if a>cursor:assert verify(cursor,a,0,1)
        cursor=b
    if r.upper()>cursor:assert verify(cursor,r.upper(),0,1)
for p in pairs:
    fs=[gap(p,s) for s in ends]
    flip=fs[1]<fs[0];lo,hi=sorted(fs,key=float)
    for sg in (-1,1):
        contacts=[]
        for j,(pp,k) in enumerate(desc):
            if pp==p and sign[j]==sg:
                role='double' if k==-1 else ('left' if k==int(flip) else 'right')
                contacts.append((f[j],role))
        positive(t,[-sg*v for v in w],e,lo,hi,contacts)
positive(f,coef,-e,t[0],t[-1],[(a,'left-double' if i==0 else 'right' if i==9 else 'double') for i,a in enumerate(t)])
print('global minimax residual',e.str(29),'unsigned sampling times',len(t),'active frequencies',len(coef))
for a,b in zip(t,w):print(a.str(14),b.str(14))

