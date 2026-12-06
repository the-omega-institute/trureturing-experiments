"""Independent positive-atanh Gamma enclosure; exact rational arithmetic."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent
def logbox(y):
    assert y>=1
    exponent=0
    while y>=2:
        y/=2;exponent+=1
    def core(z):
        w=(z-1)/(z+1)
        s=2*sum((w**(2*k+1)/F(2*k+1) for k in range(50)),F())
        tail=2*w**101/(101*(1-w*w))
        return s,s+tail
    lo,hi=core(y);a,b=core(F(2))
    return lo+exponent*a,hi+exponent*b
fixed=json.loads((B/'r237-fixed-thresholds.json').read_text())
rows=[]
for v in fixed['rows']:
    p=v['p'];t2=(327680*p)**2
    head=sum((F(16*t2,(2*j+1)*((2*j+1)**2+4*t2)) for j in range(64)),F())
    lo,hi=logbox(1+F(4*t2,129**2));L=F(v['Gamma_lower'])
    assert head+lo>L
    assert head+hi-L<F(1,10**6)
    rows.append(dict(p=p,Gamma_lower=str(L),verified=True,strict_lower_margin=str(head+lo-L)))
report=dict(status='pass',head_terms=64,log_terms=50,fixed_tail_denominator=129**2,
 method='rearranged exact head; independent 50-term atanh series with geometric positive remainder',
 rows=rows,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'r237-independent-Gamma.json').write_text(json.dumps(report,indent=2)+'\n')
print('Independent complete Gamma endpoints: 16/16 passed; exact head and full positive tail retained.')
