#!/usr/bin/env python3
"""Exact check of the cubic certificate: every graph of class H with exact tables has q <= q_s.

Numbers live in Q(t), t the real root of 288 t^3 - 2255 t^2 + 7625 t - 2250 (t = p_*).
usage: radial-cone-class-h-exact-certificate.py [--cert=FILE] [--break=qbar|sign|mult|table]
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, json, os, sys, time
from fractions import Fraction as Fr
from flint import fmpq, fmpz, fmpq_mat, arb, ctx
ctx.prec=400
T0=time.time(); HERE=os.path.dirname(os.path.abspath(__file__))
OPT=dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'))
BREAK=OPT.get('break'); CERT=OPT.get('cert',os.path.join(HERE,'radial-cone-class-h-exact-certificate.json'))
OK=True
def check(name,cond):
    global OK; OK=OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ')+name,flush=True)
# ------------------------------------------------------------------ the field Q(t)
MP=[fmpq(-2250),fmpq(7625),fmpq(-2255),fmpq(288)]
class K:
    __slots__=('c',)
    def __init__(s,a=0,b=0,c=0): s.c=(fmpq(a),fmpq(b),fmpq(c))
    def __add__(s,o): return K(*[x+y for x,y in zip(s.c,o.c)])
    def __sub__(s,o): return K(*[x-y for x,y in zip(s.c,o.c)])
    def __neg__(s): return K(*[-x for x in s.c])
    def scale(s,r): return K(*[x*r for x in s.c])
    def __mul__(s,o):
        d=[fmpq(0)]*5
        for i in range(3):
            if s.c[i]!=0:
                for j in range(3): d[i+j]+=s.c[i]*o.c[j]
        for k in (4,3):
            if d[k]!=0:
                f=d[k]/MP[3]
                for j in range(4): d[k-3+j]-=f*MP[j]
        return K(d[0],d[1],d[2])
    def zero(s): return all(x==0 for x in s.c)
    def ball(s): return arb(s.c[0])+THETA*arb(s.c[1])+THETA*THETA*arb(s.c[2])
def poly(x): return ((MP[3]*x+MP[2])*x+MP[1])*x+MP[0]
lo,hi=fmpq(3,10),fmpq(35,100)
check('one sign change of the minimal polynomial on [3/10,7/20], positive slope there',poly(lo)<0<poly(hi) and all(3*288*x*x-2*2255*x+7625>0 for x in (0.3,0.35)) and 2255**2<3*288*7625)
for _ in range(420):
    m=(lo+hi)/2
    if poly(m)<0: lo=m
    else: hi=m
THETA=arb(lo).union(arb(hi))
QS=K(fmpq(14457173,354826000),fmpq(-141839,106447800),fmpq(91932,554415625))
SS=K(fmpq(390685,1652),fmpq(-2204887,29736),fmpq(20212,2065)); PS=K(0,1,0)
q3=QS*QS*QS;q2=QS*QS
check('q_s is a root of the archived cubic',(q3.scale(fmpq(266119500000000))-q2.scale(fmpq(30120889000000))+QS.scale(fmpq(1135087723625))-K(14242857588)).zero())
print('       t   =',THETA.str(20),'\n       q_s =',QS.ball().str(25),'\n       s_* =',SS.ball().str(20))
if BREAK=='qbar': QS=QS-K(fmpq(1,10**12))
# ------------------------------------------------------------------ the 203 partitions
MARKS='abcxyz'
def canon(l):
    s={}; return tuple(s.setdefault(v,len(s)) for v in l)
PAT=sorted({canon(t) for t in itertools.product(range(6),repeat=6)}); IDX={p:i for i,p in enumerate(PAT)}; N=len(PAT)
def name(p):
    return '|'.join(''.join(MARKS[i] for i in range(6) if p[i]==b) for b in range(max(p)+1))
NAME=[name(p) for p in PAT]; BY={n:i for i,n in enumerate(NAME)}
def rel(r,s): return 0 if r==s else (2 if r//4==s//4 else 1)
KER=[[(2,1,0)[rel(r,s)] for s in range(12)] for r in range(12)]
def stats(p):
    m=max(p)+1; z=[0]*8
    for rest in itertools.product(range(12),repeat=m-1):
        s=(0,)+rest; w=1
        for t in range(3):
            w*=KER[s[p[t]]][s[p[3+t]]]
            if not w: break
        if not w: continue
        a,b,c=s[p[0]],s[p[1]],s[p[2]]; r=(rel(a,b),rel(a,c),rel(b,c))
        z[0]+=w
        if r==(2,2,2): z[1]+=w
        for k in range(3):
            if r[k]==0: z[2+k]+=w
            elif r[k]==2: z[5+k]+=w
    return [12*v for v in z]             # the first ray is fixed above, factor 12
ST=[stats(p) for p in PAT]
M=[z[0] for z in ST]
check('203 partitions, all masses positive',N==203 and min(M)>0)
qP=[fmpq(z[1],z[0]) for z in ST]
LAM0,M0=fmpq(1,25),fmpq(1,100)
if BREAK=='table': LAM0=fmpq(1,25)+fmpq(1,10**9)
TL=[[(fmpq(z[2+k])-fmpq(z[5+k],3))/z[0]-LAM0 for z in ST] for k in range(3)]
TM=[[fmpq(3*(z[2+k]+z[5+k]),2*z[0])-fmpq(1,2)-M0 for z in ST] for k in range(3)]
# ------------------------------------------------------------------ symmetry
GROUP=[g+tuple(3+i for i in g) for g in itertools.permutations(range(3))]
def image(p,g):
    lab=[None]*6
    for v in range(6): lab[g[v]]=p[v]
    return canon(lab)
PERM=[[IDX[image(p,g)] for p in PAT] for g in GROUP]
swap=[k for k,g in enumerate(GROUP) if g[2]==2]
def reps(gs): return [min(PERM[g][P] for g in gs) for P in range(N)]
RS=reps(range(6)); RAB=reps(swap)
PAIRS=[(0,1),(0,2),(1,2)]
CARRY=[next(k for k,g in enumerate(GROUP) if {g[0],g[1]}==set(pr)) for pr in PAIRS]
INV=[next(h for h,H in enumerate(GROUP) if all(H[GROUP[g][i]]==i for i in range(3))) for g in range(6)]
BACK=[[RAB[PERM[INV[CARRY[k]]][P]] for P in range(N)] for k in range(3)]   # beta_pair(P) = beta_ab(BACK)
# ------------------------------------------------------------------ correlation inequalities (Lemma 12)
def join(p,r):
    lab=list(p)
    for i in range(6):
        for j in range(i):
            if r[i]==r[j] and lab[i]!=lab[j]:
                o,n=lab[i],lab[j]; lab=[n if v==o else v for v in lab]
    return canon(lab)
def bform(q):
    """four coefficient vectors (u,v,w,t) of B = (u.p)(v.p)-(w.p)(t.p), in the weights w_P=M_P p(P)"""
    R=PAT[BY[q['wiring']]]; e,f=[tuple(MARKS.index(ch) for ch in ev) for ev in q['events']]
    ap=None if q['apart'] is None else tuple(MARKS.index(ch) for ch in q['apart'])
    kind=q['kind']
    if kind=='pos': assert ap is None
    if kind=='neg': assert ap is not None and e[0]==ap[0] and f[0]==ap[1]
    if kind=='self': assert ap is not None and e[0]==f[0]==ap[0]
    v=[{} for _ in range(4)]
    for P in range(N):
        J=join(PAT[P],R); x=fmpq(12**(max(J)+1),M[P])
        if ap is not None and J[ap[0]]==J[ap[1]]: continue
        E=J[e[0]]==J[e[1]]; F=J[f[0]]==J[f[1]]
        if kind in ('pos','self'): k=0 if (E and F) else 1 if not (E or F) else 2 if E else 3
        else: k=0 if (E and not F) else 1 if (F and not E) else 2 if (E and F) else 3
        v[k][P]=x
    return v
# ------------------------------------------------------------------ the certificate
J=json.load(open(CERT)); G=len(J['forms'])
gid=[None]*N
for g,names in enumerate(J['factors']):
    for nm in names:
        if nm=='rest': rest=g
        else:
            for k in range(6): gid[PERM[k][BY[nm]]]=g
gid=[rest if x is None else x for x in gid]
def num(s): return fmpq(Fr(s).numerator,Fr(s).denominator)
UNK=[];VAL={}
CO=[]
for g,f in enumerate(J['forms']):
    d={}
    for key in ('l','beta_ab','gamma_ab'):
        for nm,s in f[key].items():
            idx=(g,key,BY[nm])
            if s.startswith('~'): UNK.append(idx);VAL[idx]=None
            else: VAL[idx]=K(num(s))
    ins=[]
    for i,q in enumerate(f['inequalities']):
        idx=(g,'mu',i); s=q['multiplier']
        if s.startswith('~'): UNK.append(idx);VAL[idx]=None
        else: VAL[idx]=K(num(s))
        b=bform(q)
        if BREAK=='sign' and g==1 and i==0: b=[b[2],b[3],b[0],b[1]]
        ins.append([[{PERM[h][P]:x for P,x in v.items()} for v in b] for h in range(6)])
    CO.append(ins)
def bcoef(g,i,a,b):
    """coefficient of w_a w_b in the sum of the six images of inequality i of form g"""
    s=fmpq(0)
    for u,v,w,t in CO[g][i]:
        s+=u.get(a,0)*v.get(b,0)-w.get(a,0)*t.get(b,0)
        if a!=b: s+=u.get(b,0)*v.get(a,0)-w.get(b,0)*t.get(a,0)
    return s
def terms(g,a,b):
    """Q_g[a,b] as a list (index, coefficient in Q(t)) , a<=b"""
    out=[]
    dq=lambda P:QS-K(qP[P])
    out.append(((g,'l',RS[a]),dq(b)))
    if a!=b: out.append(((g,'l',RS[b]),dq(a)))
    for key,T in (('beta_ab',TL),('gamma_ab',TM)):
        for k in range(3):
            out.append(((g,key,BACK[k][a]),K(T[k][b])))
            if a!=b: out.append(((g,key,BACK[k][b]),K(T[k][a])))
    for i in range(len(CO[g])):
        x=bcoef(g,i,a,b)
        if x!=0: out.append(((g,'mu',i),K(-x)))
    return out
def cubic(m):
    out=[]
    for v in sorted(set(m)):
        r=list(m);r.remove(v);r.sort()
        out+=terms(gid[v],*r)
    return out
sup=sorted({PERM[k][BY[n]] for n in ('abcxyz','abxyz|c','axyz|b|c','a|bxz|c|y','a|b|c|xyz','a|b|c|x|y|z') for k in range(6)})
off=[P for P in range(N) if P not in sup]
def orbit3(ms):
    seen=set();out=[]
    for m in ms:
        if m in seen: continue
        out.append(m)
        for g in range(6): seen.add(tuple(sorted(PERM[g][v] for v in m)))
    return out
R0=orbit3(itertools.combinations_with_replacement(sup,3))
check('12 support partitions, %d orbits of cubic monomials on them'%len(R0),len(sup)==12)
# exact solution for the marked multipliers
rows=[tuple(sorted(BY[n] for n in m)) for m in J['rows']]
pos={u:i for i,u in enumerate(UNK)}; n=len(UNK)
check('as many equations as marked multipliers: %d'%n,len(rows)==n)
A=fmpq_mat(3*n,3*n);B=fmpq_mat(3*n,1); BAS=[K(1),K(0,1),K(0,0,1)]
for r,m in enumerate(rows):
    acc={};rhs=K()
    for idx,co in cubic(m):
        if VAL[idx] is None: acc[idx]=acc.get(idx,K())+co
        else: rhs=rhs-co*VAL[idx]
    for idx,co in acc.items():
        for j in range(3):
            z=co*BAS[j]
            for i in range(3): A[3*r+i,3*pos[idx]+j]=z.c[i]
    for i in range(3): B[3*r+i,0]=rhs.c[i]
try:
    X=A.solve(B)
    for u,i in pos.items(): VAL[u]=K(X[3*i,0],X[3*i+1,0],X[3*i+2,0])
    check('the marked multipliers are determined by the exact linear system',True)
except ZeroDivisionError:
    check('the marked multipliers are determined by the exact linear system',False);print('RESULT: FAILED');sys.exit(1)
if BREAK=='mult': VAL[(1,'mu',0)]=VAL[(1,'mu',0)].scale(1+fmpq(1,10**12))
print('       longest numerator or denominator: %d digits'%max(len(str(z.p))+len(str(z.q)) for u in UNK for z in VAL[u].c),'; %.0f s'%(time.time()-T0))
BALL={k:v.ball() for k,v in VAL.items()}
dev=max(abs(float((BALL[(g,key,BY[nm])]).mid())-float(s[1:]))/max(1e-30,abs(float(s[1:]))) for g,f in enumerate(J['forms']) for key in ('l','beta_ab','gamma_ab') for nm,s in f[key].items() if s.startswith('~'))
print('       largest relative change of a marked multiplier (l, beta, gamma): %.1e'%dev)
# signs of the multipliers
check('every mu > 0',all(BALL[k]>0 for k in BALL if k[1]=='mu'))
check('every l >= 0 (exact zeros allowed)',all(BALL[k]>0 or VAL[k].zero() for k in BALL if k[1]=='l'))
check('l_g(P) > 0 whenever P belongs to the factor L_g',all(BALL[(gid[P],'l',RS[P])]>0 for P in range(N)))
# equalities on the support
bad=0
for m in R0:
    s=K()
    for idx,co in cubic(m): s=s+co*VAL[idx]
    bad+=not s.zero()
check('all %d support coefficients vanish exactly (%d do not)'%(len(R0),bad),bad==0)
def value(ts):
    s=arb(0)
    for idx,co in ts: s+=co.ball()*BALL[idx]
    return s
def orbit2(ps):
    seen=set();out=[]
    for m in ps:
        if m in seen: continue
        out.append(m)
        for g in range(6): seen.add(tuple(sorted((PERM[g][m[0]],PERM[g][m[1]]))))
    return out
R1=orbit3(tuple(sorted(p+(k,))) for p in itertools.combinations_with_replacement(sup,2) for k in off)
v=[value(cubic(m)) for m in R1]
check('%d orbits w_i w_j w_k, i,j on the support, k off it: all coefficients > 0'%len(R1),all(x>0 for x in v))
P2=orbit2(itertools.combinations_with_replacement(off,2)); cnt=0;good=True
for g in range(G):
    for m in P2:
        good=good and value(terms(g,*m))>0; cnt+=1
check('%d coefficients Q_g[k,l], k,l off the support: all > 0'%cnt,good)
P1=orbit2(tuple(sorted((s,k))) for s in sup for k in off)
check('%d coefficients Q_%d[s,k], s on, k off the support: all > 0'%(len(P1),rest+1),all(gid[k]==rest for k in off) and all(value(terms(rest,*m))>0 for m in P1))
# ------------------------------------------------------------------ strictness: finite facts of the last step
def finer(r,p): return all(p[i]==p[j] for i in range(6) for j in range(i) if r[i]==r[j])
UU,SS0=BY['a|b|c|x|y|z'],BY['a|b|c|xyz']
nb=lambda P:max(PAT[P])+1
check('no support partition has 5 blocks, only a|b|c|x|y|z has 6',all(nb(P)!=5 for P in sup) and [P for P in sup if nb(P)==6]==[UU])
LT=[[(fmpq(z[2+k])-fmpq(z[5+k],3))/z[0] for z in ST] for k in range(3)]
good=True
for R in sup:
    if R in (UU,SS0): continue
    up=[P for P in sup if finer(PAT[R],PAT[P])]
    good=good and any(all(LT[k][P]>=fmpq(1,5) for P in up) for k in range(3))
check('for R on the support other than U and S some pair has Lambda >= 1/5 on every support partition above R',good)
up=[P for P in sup if finer(PAT[SS0],PAT[P])]
eq=[[P for P in up if LT[k][P]==fmpq(1,25)] for k in range(3)]
check('above S: every Lambda >= 1/25, all three equal to 1/25 only at S, and there every M = 1/25',
      all(LT[k][P]>=fmpq(1,25) for k in range(3) for P in up) and [P for P in up if all(P in e for e in eq)]==[SS0]
      and all(fmpq(3*(ST[SS0][2+k]+ST[SS0][5+k]),2*ST[SS0][0])-fmpq(1,2)==fmpq(1,25) for k in range(3)))
# ------------------------------------------------------------------ tables that hold only approximately
# lead = sum_g L_g l_g ; tab = sum_g L_g beta_g,ab.  c*lead -+ tab is copositive if, after a positive scaling v,
# its diagonal beats the negative part of the rest of each row (then it dominates a positive semidefinite matrix).
def copositive(key,c):
    L=[[(BALL[(gid[i],'l',RS[j])]+BALL[(gid[j],'l',RS[i])])/2 for j in range(N)] for i in range(N)]
    B=[[(BALL[(gid[i],key,RAB[j])]+BALL[(gid[j],key,RAB[i])])/2 for j in range(N)] for i in range(N)]
    for sg in (1,-1):
        m=[[c*L[i][j]+sg*B[i][j] for j in range(N)] for i in range(N)]
        neg=[[(j,-m[i][j]) for j in range(N) if j!=i and not m[i][j]>=0] for i in range(N)]
        f=[[(j,float(x.mid())) for j,x in r] for r in neg]; d=[float(m[i][i].mid()) for i in range(N)]
        if min(d)<=0: return False
        v=[1.0]*N
        for _ in range(300):
            v=[sum(x*v[j] for j,x in f[i])/d[i]+1e-6 for i in range(N)]; t=max(v); v=[x/t for x in v]
        v=[arb(x) for x in v]
        if not all(m[i][i]*v[i]>sum((x*v[j] for j,x in neg[i]),arb(0)) for i in range(N)): return False
    return True
check('500*leading -+ sum_g L_g beta_g is copositive',copositive('beta_ab',500))
check('350*leading -+ sum_g L_g gamma_g is copositive',copositive('gamma_ab',350))
print('       time %.0f s'%(time.time()-T0))
print('RESULT: as stated' if OK else 'RESULT: FAILED')
sys.exit(0 if OK else 1)
