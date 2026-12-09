from pathlib import Path
from fractions import Fraction as Q
from math import gcd
import json,sys,hashlib
from collections import Counter
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
C=Counter()
def ck(p,k):
 assert p,k
 C[k]+=1
def read(p):return json.loads(p.read_text())
def ball(x):
 x=Q(x);return arb(x.numerator)/x.denominator
def outer(x):return [x.lower().str(80),x.upper().str(80)]
def cf(A,S):
 ds=[]; qs=[1];p0,p1=1,0;q0,q1=0,1
 while A:
  a,r=divmod(S,A);ds.append(a)
  p0,p1=p1,a*p1+p0;q0,q1=q1,a*q1+q0
  qs.append(q1);A,S=r,A
 return ds,qs
def local(B,ds,qs):
 j=next(i for i,q in enumerate(qs) if q>B)
 return sum(ds[:j]),j

def finite():
 ctx.prec=256
 for S in range(2,65):
  for A in range(1,S):
   if gcd(A,S)!=1:continue
   ds,qs=cf(A,S);D=sum(ds);mu=Q(1,6*S*S)
   p2=p3=Q(0)
   for n in range(1,S):
    u=Q((n*A)%S,S);p2+=u*u-u+Q(1,6)-mu;p3+=u**3-Q(3,2)*u*u+u/2
    Dn,j=local(n,ds,qs)
    ck(abs(p2)<=2*Dn+Q(1,6),'local_B2_prefix')
    ck(abs(p3)<=Dn,'local_B3_prefix')
    ck(qs[j]>n and sum(ds[:j])==Dn,'local_denominator_index')
   # finite tail Abel identity tested with exact sequences including seams
   v=[Q(0)]
   for n in range(1,4*S+1):
    u=Q(n*A%S,S);v.append(u*u-u+Q(1,6)-mu)
   pref=[Q(0)]
   for x in v[1:]:pref.append(pref[-1]+x)
   K=max(1,S//5);B=max(K+1,S//2)
   if B>=S:continue
   DL,j=local(B,ds,qs);cl=2*DL+Q(1,6);cg=2*D+Q(1,6);M=4*S
   for r in (2,3):
    direct=sum((v[n]/n**r for n in range(K+1,M+1)),Q(0))
    transformed=-pref[K]/(K+1)**r+pref[M]/M**r+sum((pref[n]*(Q(1,n**r)-Q(1,(n+1)**r)) for n in range(K+1,M)),Q(0))
    ck(direct==transformed,'exact_finite_Abel_endpoints')
    infinite_radius=2*cl/(K+1)**r+cg/(B+1)**r
    remaining=2*cg/(M+1)**r
    ck(abs(direct)<=infinite_radius+remaining,'localized_complete_tail_budget')

def physical():
 ctx.prec=16000
 inp=read(ROOT/'r519/input.json');src=read(ROOT/'r519/source704.json');sm=read(ROOT/'r519/smooth.json');geo=read(ROOT/'r519/anchor_exclusion.json');inh=read(ROOT/'r558/joint_supplier.json')['physical'];saved=read(ROOT/'r560/finite_wilton.json')['original_band']
 A,S=int(inp['A']),int(inp['S']);ds,qs=cf(A,S)
 K=2**367;B=2**383;DK,JK=local(K,ds,qs);DB,JB=local(B,ds,qs);D=sum(ds)
 mu=1/(6*arb(S)**2);a=ball(Q(int(inp['a_num']),int(inp['a_den'])))
 h=arb(1)/90;M=22804
 ck((src['K_bits'],src['left'],src['right'],src['p'])==(367,M,562,704),'fixed_quadrature_schedule')
 ck(B<S and K<B,'localized_cutoff_order')
 C2K=2*arb(DK)+arb(1)/6;C2B=2*arb(DB)+arb(1)/6;C2=2*arb(D)+arb(1)/6
 left=mu*(-M*h).exp()/2+C2K*(-2*M*h).exp()/(2*arb(1).exp())+abs(a)*DK*(-3*M*h).exp()/18
 source=mu/K+2*C2B/(K+1)**2+C2/(B+1)**2+abs(a)/3*(2*DB/arb(K+1)**3+D/arb(B+1)**3)
 old=src['error_components'];disc=arb(old['discretization']);right=arb(old['right'])
 radius=left+source+disc+right
 ck(radius<arb('3.1e-217'),'improved_analytic_radius')
 finite=arb(src['approximation'])
 ck(finite.rad()>=arb(src['arithmetic_radius']).upper(),'saved_arithmetic_radius_retained')
 J=finite+arb(0,radius.upper())
 scale=arb(10)**sm['smooth_floor_places'];smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
 green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
 F0=smooth-J+arb(0,green)
 Y=arb(inh['fresh_Y_ball_absolute_precision_retained'])
 qc,rc,pn,pv,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
 p,pp,q,qp=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
 def coord(s):
  z=(1+s)/(2+s);v=(p+pp*z)/(q+qp*z)
  return integer+(pn+pv*v)/(qc+rc*v)
 star=coord(Q(253213163,1337468359));yc=Q(int(inp['y_num']),int(inp['y_den']));R=Q(1,2*star.denominator**2)
 ds2=saved['digits']+[35,2]
 pp2,p2,qp2,q2=1,0,0,1
 for digit in ds2:pp2,p2,qp2,q2=p2,digit*p2+pp2,q2,digit*q2+qp2
 center=integer+Q(p2,q2);leftend=integer+Q(2*p2+pp2,2*q2+qp2)
 def omega(v):return v*(-v.log()+arb(3)/2)
 def transfer(x):
  d=ball(x-yc);return F0+Y*d+arb(0,(14*d+omega(d)).upper())
 Fr=transfer(center)
 ck(Fr>arb('1.11e-216'),'positive_original_center')
 # For any xi in [0,1/2], exact offset is bounded by this actual endpoint gap.
 reach=ball(center-leftend)
 cylinder=Fr-arb(0,(Y*reach+14*reach+omega(reach)).upper())
 ck(cylinder>arb('1.00e-216'),'whole_CF_half_cylinder_positive')
 ck(star+6*R<leftend<center<star+14*R,'whole_CF_cylinder_in_supplier_interval')
 # Linear interval through same exact yc; any original root lies in this band.
 # use inherited 6R,14R box modulus upper and original radius F0.
 ck(abs(arb(sm['original_window_coordinate'])+Y*ball(center-yc))<1,'same_original_supplier_segment')
 Fstar=transfer(star)
 rootlo=-Fstar.upper()/(Y.upper()+14+(-ball(6*R).log()+arb(3)/2))
 roothi=-Fstar.lower()/(Y.lower()-14-(-ball(6*R).log()+arb(3)/2))
 ck(rootlo>ball(6*R) and roothi<ball(14*R),'refined_all_root_band_in_old_band')
 return {'original_source_input_sha256':hashlib.sha256((ROOT/'r519/input.json').read_bytes()).hexdigest(),'D':D,'DK':DK,'JK':JK,'DB':DB,'JB':JB,'new_left':outer(left),'new_source':outer(source),'new_analytic_radius':outer(radius),'F_at_original_anchor':outer(F0),'F_at_stage2767_center':outer(Fr),'all_xi_0_to_half_F':outer(cylinder),'center_to_half_endpoint_Y_cost':outer(Y*reach),'center_offset_in_R':outer(ball((center-star)/R)),'conditional_all_root_offsets_in_R':[outer(rootlo/ball(R))[0],outer(roothi/ball(R))[1]]}
finite();data=physical();result={'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'counts':dict(C),'total':sum(C.values()),'physical':data,'new_Lean_evidence':False}
(OUT/'independent_check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
