"""Independent complete-row audit in normalized affine coordinates."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,sys
B=Path(__file__).parent
source,result,dest=map(Path,sys.argv[1:]);raw=source.read_bytes();data=json.loads(raw);reported=json.loads(result.read_bytes())
assert reported['source_receipts_sha256']==hashlib.sha256(raw).hexdigest()
checks=0;rows_checked=0

def expect(p):
 global checks
 checks+=1
 assert p

def normalized(v,b,c,H,r):
    m=min(v);spread=max(v)-m
    if any(2*r*r<h for h in H):return False
    if spread==0:return all((2*r*r-h)**2>=2*(2**28)**2*x for h,x in zip(H,b))
    lower=F(-1,spread);strict=True;upper=None
    for vi,bi,ci,hi in zip(v,b,c,H):
        d=2*r*r-hi
        const=d*d-2*(2**28)**2*bi
        slope=d*d*(vi-m)-2*(2**28)**2*(ci-m*bi)
        if not slope:
            if const<0:return False
        elif slope>0:
            t=F(-const,slope)
            if t>lower:lower,strict=t,False
        else:
            t=F(-const,slope)
            upper=t if upper is None else min(upper,t)
    return upper is None or lower<upper or (lower==upper and not strict)

for native,report in zip(data['receipts'],reported['receipts']):
    expect(native['carrier']==report['carrier'])
    v=native['weights'];b=native['fourth_rows'];c=list(map(int,native['weighted_row_numerators']));H=native['residue_rows']
    k=report['affine_k'];s=F(report['ratio']);m=min(v);q=max(v)
    expect(normalized(v,b,c,H,k))
    expect(k==0 or not normalized(v,b,c,H,k-1))
    for vi,bi,ci,hi in zip(v,b,c,H):
        # Direct original a+b*v representation, rather than endpoint vectors.
        aa=s.denominator*q-s.numerator*m;bb=s.numerator-s.denominator
        w=aa+bb*vi;action=aa*bi+bb*ci;d=2*k*k-hi
        expect(w>0 and action>=0 and d>=0)
        expect(d*d*w>=2*(2**28)**2*action)
        rows_checked+=1
    floor=F(native['Gamma_lower'])/2-F(58443,524288)-F(k,2**20)-F(1435648021,344064000)
    expect(floor==F(report['floor']))
    failure=report['rejected_previous_integer']
    if failure is not None and failure['reason']=='separated bounds':
        As=[];Bs=[]
        for i in [failure['lower_row'],failure['upper_row']]:
            d=2*(k-1)**2-H[i]
            As.append(d*d*(v[i]-m)-2*(2**28)**2*(c[i]-m*b[i]))
            Bs.append(d*d*(q-v[i])-2*(2**28)**2*(q*b[i]-c[i]))
        expect(list(map(str,[As[0],Bs[0]]))==failure['lower_coefficients'])
        expect(list(map(str,[As[1],Bs[1]]))==failure['upper_coefficients'])
        expect((-As[1])*Bs[0]+As[0]*Bs[1]==int(failure['negative_elimination'])<0)
floor,p=min((F(row['floor']),row['carrier']) for row in reported['receipts'])
expect(floor==F(reported['band_floor']) and p==reported['minimum_carrier'])
output=dict(status='pass',complete_rows=rows_checked,exact_assertions=checks,carriers=len(reported['receipts']),
 independent_parameter='w=1+t(v-min(v)); strict left boundary',
 direct_integer_representation='a+b*v',full_native_matrix_replay=False,Lean_verified=False,
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 native_receipts_sha256=hashlib.sha256(raw).hexdigest(),audited_result_sha256=hashlib.sha256(result.read_bytes()).hexdigest())
dest.write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2))
