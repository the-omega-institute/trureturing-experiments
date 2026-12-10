"""Independent absolute-level consumer of the reviewed recovered source.

The original full-window physical and BBLS reconstruction remains conditional.
This excludes digit five from the retained native band without monotonicity.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
from importlib.util import spec_from_file_location,module_from_spec
from flint import arb,ctx
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;DATA=HERE.parents[1]
def read(path):return json.loads((DATA/path).read_text())
def ab(v):
 v=Q(v);return arb(v.numerator)/v.denominator
def s(v):return v.str(180,more=True)
def main():
 ctx.prec=60000;count=0
 def ck(v):
  nonlocal count
  assert v;count+=1
 # Direct finite source controls independently expand Bernoulli polynomials.
 ctx.prec=384
 spec=spec_from_file_location('review626_direct',DATA/'r501/flattened_laplace.py')
 flat=module_from_spec(spec);spec.loader.exec_module(flat)
 for den0 in range(2,10):
  for num0 in range(1,den0):
   for K in [1,2,7,19]:
    evaluator=flat.Evaluator(K+1,num0,den0)
    for T in [Q(1,11),Q(3,2)]:
     t=ab(T);a=arb(1)/7;direct=arb(0)
     for n in range(1,K+1):
      f=Q((n*num0)%den0,den0);b2=f*f-f+Q(1,6);b3=f*f*f-Q(3,2)*f*f+f/2
      direct+=(n*ab(b2)-a/3*ab(b3))*(-n*t).exp()
     ck(flat.extract(evaluator.nested(t),a).overlaps(direct))
 ctx.prec=60000
 source=json.loads((HERE/'independent_parent_level.json').read_text())
 inp=read('r519/input.json');band=read('r611/native_child.json');sm=read('r519/smooth.json');phy=read('r558/joint_supplier.json')['physical']
 q=int(band['centers'][-1]['q']);q0=int(band['centers'][-1]['qprev']);Qden=4*q+q0;B=5*q+q0
 r=Q(*map(int,band['centers'][-1]['r']));xi=r+Q(1,q*Qden);alpha=r+Q(1,q*B);yc=Q(int(inp['y_num']),int(inp['y_den']))
 Y=arb(phy['fresh_Y_ball_absolute_precision_retained']);scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
 disp=ab(xi-yc);d=abs(disp);transport=d*(arb(31)/2-d.log())
 Fxi=smooth-arb(source['complete_source'])+arb(0,green)+Y*disp+arb(0,transport.upper())
 eps=5/Y;den=arb(Qden);A0=Y/den**2
 E2=2*(2+den.log()+eps)/den**2+8/den**3+2/den**4
 ck(E2<arb('7e-2908'))
 aa=(Fxi.lower()-E2)/A0;bb=(Fxi.upper()+E2)/A0
 W=lambda x:(den-x*q)/(4*den+x*q0)
 wlo,whi=W(bb),W(aa)
 ck(ab(Q(1,5))<wlo<whi<ab(Q(1,4)))
 ck(wlo>arb('0.20') and whi<arb('0.23'))
 # Every native root obeys aa<s<bb by the complete signed envelope;
 # W decreases on the positive native denominator and alpha=W(Qden/B).
 ck(W(den/B).overlaps(ab(Q(1,5))))
 ck(Fxi>0 and arb(source['F_alpha'])<0)
 # Recover exact original native s endpoint ranges; no new containing-band
 # or zero existence assumption is introduced by these arithmetic controls.
 for pair in band['original_root_band']:
  x=Q(*map(int,pair));native_s=ab(Qden**2*(xi-x));ck(abs(native_s)<2)
 out={'scope':'conditional native zero strip from complete BBLS signed envelope; no monotonicity, uniqueness or Lean evidence',
 'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'source_sha256':hashlib.sha256((HERE/'independent_parent_level.json').read_bytes()).hexdigest(),
 'Fxi':s(Fxi),'E2':s(E2),'s_lower':s(aa),'s_upper':s(bb),'w_lower':s(wlo),'w_upper':s(whi),'all_native_roots_digit4_conditionally':True,'same_side_digit4_pair_excluded':False,'total_assertions':count}
 (HERE/'independent_digit4_localization.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
