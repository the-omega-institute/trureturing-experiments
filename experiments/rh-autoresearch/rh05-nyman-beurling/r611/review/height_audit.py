"""Direct positive-integral enclosure of the literal rational autocorrelation.

No cotangent reciprocity theorem is assumed: the finite integral is integrated
on exact rational integer and reciprocal breakpoints, and its positive tail
is bounded by 1/cutoff. Python3.12/python-flint0.8.0; no Lean evidence.
"""
from independent_acquisition import *
def main():
 ctx.prec=256;start=time.perf_counter();r=Q(1000,2001);M=10000
 parent=load('literal_parent',ROOT/'r503/transport.py');T,L,Y,alpha=parent.original_parent()
 # frac(t)*frac(r*t)/t^2 = r -(m+r*n)/t +n*m/t^2,
 # on a segment with floor(t)=n and floor(r*t)=m.
 points=sorted(set([Q(n) for n in range(M+1)]+[Q(k)/r for k in range(1,int(r*M)+1)]))
 total=arb(0)
 for a,z in zip(points,points[1:]):
  mid=(a+z)/2;n=mid.numerator//mid.denominator;v=r*mid;m=v.numerator//v.denominator
  ck(a<z<=M and a>=n and z<=n+1 and r*a>=m and r*z<=m+1,'exact_piece_partition')
  if a==0:vv=b(r*z)
  else:vv=b(r*(z-a))-b(m+r*n)*(b(z/a)).log()+n*m*b(1/a-1/z)
  ck(vv>=0,'positive_integral_piece');total+=vv
 Hlo=total/b(r).sqrt();Hhi=(total+arb(1)/M)/b(r).sqrt();H=Hlo.union(Hhi)
 equal_unexcluded=T.overlaps(H)
 out={'scope':'rigorous finite integral plus positive 1/M tail enclosure; not Lean',
 'program_sha256':sha(Path(__file__)),'parent_program_sha256':sha(ROOT/'r503/transport.py'),
 'rational':pair(r),'cutoff':M,'intervals':len(points)-1,'finite_integral':st(total,100),
 'H_literal_enclosure':ob(H),'cotangent_T':ob(T),'Lambda':ob(L),'log10Y':ob(L/arb(10).log()),
 'T_equals_H_not_refuted_by_this_interval':equal_unexcluded,'T_minus_H':ob(T-H),
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
 (HERE/'height_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
