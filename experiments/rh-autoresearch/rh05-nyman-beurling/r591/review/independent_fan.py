"""Independent complete integer-fan slab screen from directed physical data.

Analytic cylinder identities and derivative modulus are written conditional
suppliers. This is a finite verifier of their native premises, not Lean.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,n):assert x,n;COUNT[n]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def interval(v):return arb(v[0]).union(arb(v[1]))
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def main():
 ctx.prec=22000
 inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
 src=HERE/('independent_consumed.json' if '--consume' in sys.argv else 'independent_result.json')
 data=read(src);fan=data['stage2792_fan'];q,qp=int(fan['q']),int(fan['qprev'])
 alpha=Q(qp,q);cut=Q(int(fan['cut'][0]),int(fan['cut'][1]))
 ck(cut.denominator==q and 0<alpha<1,'same_reduced_even_cut')
 Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
 yc=Q(int(inp['y_num']),int(inp['y_den']))
 def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ab(x-yc))<1
 ck(domain(cut) and domain(cut+Q(1,2*q*q)),'whole_even_half_cylinder_physical_domain')
 ck(Q(1,2)/(1-alpha/2)<1,'whole_even_half_ordered_cylinder')
 C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
 ck(0<C<arb(1)/3 and 0<M<arb(7)/25,'literal_source_constants')
 p=q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
 # w(550+521 log(1/w)) increases on (0,1/2]; its endpoint <456.
 ck((550+521*arb(2).log())/2<456,'half_cylinder_derivative_oscillation')
 ck(arb(2).log()-1-3*M/4>-1,'half_cylinder_log_cubic_remainder')
 m=p-457;ck(m>1,'complete_envelope_derivative_lower_bound')
 centers=data['physical']['centers'];row=next(r for r in centers if r['stage']==2792)
 Dcut=interval(row['D']);ck(Dcut<0 and -Dcut>1,'negative_cut_large_normalized_residual')
 samples=fan['samples']
 for n in (1,2,3):ck(interval(samples[str(n)]['D'])>0,'all_earlier_direct_child_residuals_positive')
 D4=interval(samples['4']['D']);ck(D4<0 and -D4>1,'first_negative_child_large_residual')
 R=ab(4+alpha);w=1/R
 gp=p+R.log()-1-3*M*w*w+arb(0,(w*(550+521*R.log())).upper())
 p4=-R*gp-C
 ck(p4<0,'first_negative_child_negative_side_slope')
 pn=-p-2*C;ck(pn<0,'terminal_one_negative_side_slope')
 out={'scope':'conditional complete first-fan slab screen; uncompiled written analysis',
  'program_sha256':sha(Path(__file__)),'independent_source_sha256':sha(src),
  'stage':2792,'first_negative_index':4,'cut_D':ob(Dcut),'cut_p':ob(p),
  'm_half_cylinder':ob(m),'first_negative_D':ob(D4),'first_negative_p':ob(p4),
  'terminal_one_p':ob(pn),'all_n_ge_one_slab_excluded':True,
  'terminal_one_slab_excluded':True,'original_pair_exclusion_claimed':False,
  'justification':'For n>=2, E_n=Dcut+g(1/(n+alpha)), g prime>=m>1, so E_n decreases. E2,E3 positive and E4 negative; n0=4. For n>=4, -D_n>=-D4>1 and p_n<0 imply a_n=exp(p_n-1)<1, contradicting -D_n/a_n<=3/4. n1 is directly positive. At terminal cut Dcut<-1 and p_negative=-p-2C<0 give same contradiction. This screens center slabs and assumes no arbitrary-pair slab necessity.',
  'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
 target=HERE/('independent_fan_consumed.json' if '--consume' in sys.argv else 'independent_fan.json')
 target.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
