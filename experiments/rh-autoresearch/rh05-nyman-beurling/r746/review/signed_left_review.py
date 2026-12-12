"""Independent exact degree-three moment and strict signed-left-tail check."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'r535/review'))
from floor_moment_stack import moment_stack,memo
from euler_review import moment
checks=0
def ck(v):
    global checks
    assert v
    checks+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ar(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(140,more=True)
def main():
    global checks
    ctx.prec=60000
    inp=json.loads((ROOT/'r519/input.json').read_text())
    old=json.loads((ROOT/'r740/second_cubic.json').read_text())
    A,S,K=int(inp['A']),int(inp['S']),2**488
    a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==Q(A,S));ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))))
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7')
    # n=k+1; R=A*n-S*floor(A*n/S), p+degree<=3.
    def weighted(p,degree,N,aa,ss):
        ans=Q(0)
        for nf in range(degree+1):
          for nk in range(degree-nf+1):
            nb=degree-nf-nk
            coef=comb(degree,nf)*comb(degree-nf,nk)*(-ss)**nf*aa**(nk+nb)
            for j in range(p+1):
              ans+=coef*comb(p,j)*moment_stack(nk+j,nf,N,aa,aa,ss)
        return ans/ss**degree
    for ss in range(1,8):
      for aa in range(ss):
        for nn in (0,1,3,8):
          for p in range(2):
            for d in range(4-p):
              got=weighted(p,d,nn,aa,ss)
              want=sum(Q(n**p)*Q((n*aa)%ss,ss)**d for n in range(1,nn+1))
              ck(got==want)
    terms={(p,d):weighted(p,d,K,A,S) for p,d in ((1,2),(1,1),(1,0),(0,3),(0,2),(0,1))}
    M0=terms[1,2]-terms[1,1]+terms[1,0]/6-a*(terms[0,3]-Q(3,2)*terms[0,2]+terms[0,1]/2)/3
    mu,c2,c3=map(Q,(old['mu'],old['C2_K'],old['C3_K']))
    ck(mu==Q(1,6*S*S))
    D4=mu*K*(K+1)*(2*K+1)/12+c2*K*K+abs(a)*c3*K/3
    D3=mu*K*(K+1)/4+c2*(K-Q(1,2))+abs(a)*c3/6
    ck(D3==Q(old['Dhalf']))
    # The bound already implies absolute summability of the complete strict tail.
    T=(arb(-122985)/360).exp();h=arb(1)/180;w=arb(1)/360
    center=w*ar(M0)*T**3/(3*h).expm1()
    error=w*ar(D4)*T**4/(4*h).expm1()
    old_radius=w*ar(D3)*T**3/(3*h).expm1()
    ck(0<error<old_radius);ck(abs(center)+error<old_radius)
    for terms_count in (1,2,7,31):
        direct=sum((w*ar(M0)*(T*(-k*h).exp())**3/2 for k in range(1,terms_count+1)),arb(0))
        # Center has literal factor 1/2; independently check the geometric sum.
        proper_center=center/2
        ck((direct+proper_center*(-3*terms_count*h).exp()).overlaps(proper_center))
    center/=2
    # Elementary finite examples establish the D4 algebra diagnostic, not all-prefix suppliers.
    for ss in range(1,6):
      for aa in range(ss):
       for nn in (1,3,7):
        mu0=Q(1,6*ss*ss);c20=c30=Q(0);x=z=Q(0);m0=Q(0)
        for n in range(1,nn+1):
            v=Q((n*aa)%ss,ss);b2=v*v-v+Q(1,6);b3=v*(v-Q(1,2))*(v-1)
            x+=b2-mu0;z+=b3;c20=max(c20,abs(x));c30=max(c30,abs(z));m0+=n*b2-Q(1,5)*b3/3
        d40=mu0*nn*(nn+1)*(2*nn+1)/12+c20*nn*nn+Q(1,5)*c30*nn/3
        for t0 in map(Q,('1/100','1/3','2')):
            tt=ar(t0);f=arb(0)
            for n in range(1,nn+1):
                v=Q((n*aa)%ss,ss);b2=v*v-v+Q(1,6);b3=v*(v-Q(1,2))*(v-1)
                f+=ar(n*b2-Q(1,5)*b3/3)*(-n*tt).exp()
            f*=tt**3/2
            ck(abs(f-ar(m0)*tt**3/2)<ar(d40)*tt**4)
    out={'scope':'independent exact M0; conditional signed cubic and complete strict fourth-order remainder',
      'program_sha256':sha(Path(__file__)),
      'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r740/second_cubic.json','r535/review/euler_review.py','r535/review/floor_moment_stack.py']},
      'K_bits':488,'J':-122985,'first_omitted':-122987,'index_step':-2,'weight':'1/360','log_spacing':'1/180','new_nodes':0,
      'M0_exact':str(M0),'M0_arb':st(ar(M0)),'D4':str(D4),'D4_arb':st(ar(D4)),
      'center':st(center),'error':st(error),'old_radius':st(old_radius),
      'source_tail_lower':st((center-error).lower()),'source_tail_upper':st((center+error).upper()),
      'exact_prefix_supplier_verified':False,'physical_realization_verified':False,'Lean_verified':False,
      'checks':checks,'moment_memo_size':len(memo)}
    (HERE/'signed_left_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ['M0_exact','D4','dependency_sha256']},indent=2))
if __name__=='__main__':main()
