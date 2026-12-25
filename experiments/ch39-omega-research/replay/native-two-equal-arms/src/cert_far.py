"""Far region of Theorem C' (README section 4.3, Lemma 7): arms in the arm cone with x1 >= x2 >= 9/2 and
x3 <= x2, x3 in [X3LO, X3HI] (a subrange of [1, 11]), are infeasible.
Chart: w = x2/x1 in [0,1], v2 = 1/x2 in [0,2/9], x3, z1, z2, z3 in [0,1] (x1, x2 >= 2, so arms 1 and 2 are in the
arm cone for every z1, z2 in [0,1]).  The scaled class sums e_r = w v2^2 s_r are polynomials with positive
coefficients (asserted); e_r = v2^k_r Sh_r with k_r the least v2-degree, Sh_r again with positive coefficients
(asserted), so Sh_r is nondecreasing in every coordinate and its range on a box lies between the corner values.
The linear necessary conditions (lpcert.py) involve the s_r only through the ratios
  n_r s_r/(n_r s_r + n_r' s_r')   and   T_i/(T_1+T_2+T_3) with T = (s_c, s_s, s_s s_c/s_d),
so the common factor w v2^2 and the common power v2^m (m = least exponent in the ratio) cancel; each term is
bounded by v2^d * (corner values of Sh), d >= 0.  A box is refuted when these rows admit a Farkas certificate.
Boxes with x3 > x2 everywhere (outside the ordering) or with x3 + z3 < 2 everywhere (arm 3 outside the arm cone)
are skipped.  Usage: python3 cert_far.py X3LO X3HI"""
import sys, time, pickle, hashlib, sympy as sp
from flint import arb, fmpq
import lpcert, kfit
fq=lambda s: fmpq(*map(int,s.split('/'))) if '/' in s else fmpq(int(s))
X3L=fq(sys.argv[1]); X3H=fq(sys.argv[2]); V2H=fmpq(2,9)
assert 1<=X3L<X3H<=11
g=pickle.load(open('gmodel.pkl','rb')); CL=g['CL']; NN=g['n']; S=g['s']; assert CL==kfit.CL
xs=sp.symbols('x1:4'); zs=sp.symbols('z1:4'); w,v2=sp.symbols('w v2')
VARS=[w,v2,xs[2],zs[0],zs[1],zs[2]]
K=[]; SH=[]
for r in range(12):
    e=sp.expand(w*v2**2*S[r].subs({xs[0]:1/(w*v2),xs[1]:1/v2}))
    P=sp.Poly(e,*VARS); assert all(c>0 for c in P.coeffs())
    k=min(m[1] for m in P.monoms()); K.append(k)
    sh=sp.expand(e/v2**k); assert all(c>0 for c in sp.Poly(sh,*VARS).coeffs())
    SH.append(eval('lambda w,v2,x3,z1,z2,z3: '+str(sh)))
iD=CL.index((1,1,1)); iSd=[CL.index(r) for r in [(0,1,1),(1,0,1),(1,1,0)]]; iCd=[CL.index(r) for r in [(2,1,1),(1,2,1),(1,1,2)]]
def pw(v,k): return v**k if k else arb(1)
def rows_far(box):
    """the rows of lpcert.rows for this chart, with the v2 powers handled exactly"""
    lo=[arb(f(*[a for a,b in box])) for f in SH]; hi=[arb(f(*[b for a,b in box])) for f in SH]
    vl=arb(box[1][0]); vh=arb(box[1][1])
    out=[]
    for (r,r2) in lpcert.PAIRS:
        m=min(K[r],K[r2])
        Alo=NN[r]*pw(vl,K[r]-m)*lo[r]; Ahi=NN[r]*pw(vh,K[r]-m)*hi[r]
        Blo=NN[r2]*pw(vl,K[r2]-m)*lo[r2]; Bhi=NN[r2]*pw(vh,K[r2]-m)*hi[r2]
        al=(Alo/(Alo+Bhi),Ahi/(Ahi+Blo))
        out.append({r2:al, r:(al[0]-1,al[1]-1)})          # al p_r2 - (1-al) p_r <= 0
    for p in range(3):
        c,s_,d=iCd[p],iSd[p],iD
        ex=[K[c],K[s_],K[s_]+K[c]-K[d]]; m=min(ex)
        a1=pw(vl,ex[0]-m)*lo[c]; b1=pw(vh,ex[0]-m)*hi[c]
        a2=pw(vl,ex[1]-m)*lo[s_]; b2=pw(vh,ex[1]-m)*hi[s_]
        a3=pw(vl,ex[2]-m)*lo[s_]*lo[c]/hi[d]; b3=pw(vh,ex[2]-m)*hi[s_]*hi[c]/lo[d]
        f1=(a1/(a1+b2+b3),b1/(b1+a2+a3)); f2=(a2/(b1+a2+b3),b2/(a1+b2+a3)); f3=(a3/(b1+b2+a3),b3/(a1+a2+b3))
        out.append({s_:(-4*f1[1],-4*f1[0]), c:(-4*f2[1]/3,-4*f2[0]/3), d:(2*f3[0],2*f3[1])})
    return out
stats={'leaves':0,'skipped':0,'maxdepth':0,'mingap':None}
t0=time.time()
F0,F1=fmpq(0),fmpq(1)
box0=[(F0,F1),(F0,V2H),(X3L,X3H),(F0,F1),(F0,F1),(F0,F1)]
WID=[float(b-a) for a,b in box0]
def run():
    stack=[(box0,0)]
    while stack:
        box,dep=stack.pop()
        (wl,wh),(vl,vh),(x3l,x3h),_,_,(z3l,z3h)=box
        if x3l*vl>1 or x3h+z3h<2: stats['skipped']+=1; continue
        gap=lpcert.check_rows(rows_far(box))
        if gap is not None:
            stats['leaves']+=1; stats['maxdepth']=max(stats['maxdepth'],dep)
            if stats['mingap'] is None or gap<stats['mingap']: stats['mingap']=gap
            continue
        if dep>45: print('FAIL',[(str(a),str(b)) for a,b in box]); return False
        jj=max(range(6),key=lambda i:float(box[i][1]-box[i][0])/WID[i])
        a,b=box[jj]; mid=(a+b)/2
        for half in ((a,mid),(mid,b)):
            nb=list(box); nb[jj]=half; stack.append((nb,dep+1))
    return True
ok=run()
_sha=' '.join('%s:%s'%(f,hashlib.sha256(open(f,'rb').read()).hexdigest()[:16]) for f in ['cert_far.py','kfit.py','lpcert.py','gmodel.pkl'])
print('RESULT far x2>=9/2 x3 in [%s,%s] ok=%s %s %.1fs sha=[%s]'%(X3L,X3H,ok,stats,time.time()-t0,_sha))
