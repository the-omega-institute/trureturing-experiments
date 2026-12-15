from flint import arb,acb,ctx
from itertools import product,combinations
from functools import reduce
import numpy as np, math
ctx.prec=128
pi=arb.pi();unit=arb(1)
sup=(3+9*arb(3).sqrt())/2
eta=arb('0.0001')
sqr=lambda z:z.real*z.real+z.imag*z.imag
def top3(z,w,o,b):
    V=2*sqr(1+z+w); P=2*sqr(1-(z+w)/2); Q=arb(3)/2*sqr(z-w)
    # The upper bound replaces the outer matching by I.
    R=((1-2*b)**2+4*V).sqrt()
    S=((1+b)**2+4*(P+Q)).sqrt()
    if (3+R+2*S)/2 < sup-eta:return None
    tr=((o-2*b)**2+4*V).sqrt()
    triv=[(o+2*b-tr)/2,(o+2*b+tr)/2]
    h=np.array([[o,0,P.sqrt().mid()],[0,-o,Q.sqrt().mid()],[P.sqrt().mid(),Q.sqrt().mid(),-b]],float)
    vals=np.linalg.eigvalsh(h)
    def poly(x):return (x*x-1)*(x+b)-(x+o)*P-(x-o)*Q
    roots=[]
    for j,x in enumerate(vals):
        x=arb(float(x));d=arb('1e-8')
        l,r=x-d,x+d
        assert ((-1)**(3-j))*poly(l)>0 and ((-1)**(2-j))*poly(r)>0
        if roots:assert roots[-1]<l
        roots.append(l.union(r))
    cand=triv+[arb(-o)]+roots*2
    # Sum of largest three is monotone in each candidate.
    return reduce(arb.max,(sum(triple) for triple in combinations(cand,3)))
if __name__=='__main__':
    count=0; log2=arb(2).log();log3=arb(3).log()
    for start in range(1,100001,128):
        for j,zero in enumerate(acb.zeta_zeros(start,min(128,100001-start)),start):
            g=zero.imag;z=acb(0,g*(log3-log2)).exp();w=acb(0,-g*log2).exp()
            hits=[]
            for o,b in product((1,-1),repeat=2):
                val=top3(z,w,o,b)
                if val is None:continue
                loss=sup-val
                if loss<eta:hits.append((o,b,loss.str(10)))
                else:assert loss>eta
            if hits:
                count+=1
                print('hit',j,g.str(17),hits,flush=True)
                raise SystemExit

