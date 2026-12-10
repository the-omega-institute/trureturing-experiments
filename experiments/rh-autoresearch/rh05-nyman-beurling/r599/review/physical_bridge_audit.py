"""Independent complete-source Wilton dictionary and crossing charges.

The published phi_2 absolute-continuity identity is a written-mathematics
input. This program checks the transport signs, coefficient and directed
uniform constants; it does not certify that analytic input in Lean.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
import sympy as sp
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1];C=Counter()
def ck(x,k):assert x,k;C[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bd(x):return [x.lower().str(75,more=True),x.upper().str(75,more=True)]
def main():
    ctx.prec=512
    s,t,r=sp.symbols('s t r',positive=True)
    d=t-s;au=r-s;bu=t-r;eta=(bu-au)/d
    aw=(2*r*r-s*s-t*t)/(2*d)
    ck(sp.factor(aw+r*eta+(au*au+bu*bu)/(2*d))==0,'exact_weighted_log_coefficient_geometry')
    # The cumulative cusp logarithm has no independently chosen endpoint error.
    kappa=(2*arb.pi()).log()-arb.const_euler();M=arb.pi()**2/36
    Gstar=4*kappa+2/arb(1).exp();S=ab(Q(1,4));T=ab(Q(67,250))
    omega=T*(550+521*(1/T).log())
    root_error=omega+1+3*M*T*T+2*Gstar*T
    entropy=T*T/S*(1+arb(2).log());geometry=T*T/(2*arb(1).exp())
    ck(kappa<arb('1.261'),'directed_kappa_bound')
    ck(Gstar<arb('5.779'),'complete_G_series_bound')
    ck(root_error<336,'whole_physical_root_dictionary_error')
    ck(entropy<arb('.487'),'whole_crossing_entropy_charge')
    ck(geometry<arb('.014'),'whole_crossing_coefficient_geometry_charge')
    ck(root_error+entropy+geometry+1<338,'complete_crossing_constant_338')
    Csource=kappa-1
    height_sign_debit=omega+1+Csource*T
    height_absolute_debit=omega+1+3*M*T*T+Csource*T+T/8*(arb(1)/2+(8*M/3)/8)+T/arb(1).exp()
    ck(height_sign_debit<340,'reused_height_sign_charge_340')
    ck(height_absolute_debit<340,'reused_height_absolute_charge_340')
    # The bound F_BM >= kappa*((1+x)/2-sqrt(x)) >=0 follows
    # from CS and AM-GM; the upper bound uses A>=0 and -x log x<=1/e.
    for n in range(1,1001):
        x=ab(Q(n,1000));lo=kappa*((1+x)/2-x.sqrt())
        ck(lo>=0 or lo.contains(0),'finite_CS_AMGM_lower_controls')
        ck(-x*x.log()<=1/arb(1).exp() or (-x*x.log()-1/arb(1).exp()).contains(0),'finite_xlogx_upper_controls')
    source=ROOT/'r597/native_child.json';finite=ROOT/'r597/refined_source.json';original=ROOT/'r519/input.json'
    native=json.loads(source.read_text());fin=json.loads(finite.read_text())
    ck(sha(original)==native['input_sha256']==fin['input_sha256'],'same_literal_original_input')
    ck((fin['K_bits'],fin['B_bits'],fin['left'],fin['right'],fin['h'])==(432,448,26800,580,'1/90'),'unchanged_source_parameters')
    ck(len(fin['error_components'])==9,'all_nine_analytic_debits_retained')
    row=next(x for x in native['centers'] if x['stage']==2803)
    q,qp=int(row['q']),int(row['qprev']);alpha=Q(qp,q);rr=1/(3+alpha)
    endpoint=Q(*map(int,row['r']));lo,hi=[Q(*map(int,x)) for x in native['original_root_band']]
    ulo,uhi=q*q*(endpoint-hi),q*q*(endpoint-lo)
    ck(Q(1,4)<ulo<rr<uhi<Q(67,250),'actual_containing_tube_in_uniform_bridge_domain')
    slope=arb(row['p'][0]).union(arb(row['p'][1]));A=-slope
    ck(A>342,'native_slope_supports_strict_crossing_asymmetry')
    A0=arb('2.9e4074')
    log_height_prefactor=(A+340+T*A0).log()-arb(q).log()
    ck(log_height_prefactor<6061,'reused_height_window_prefactor_6061')
    fixtures=0
    for denominator in (100,10000,1000000):
        for left in (Q(0),Q(1,100),Q(1,4),Q(1,2),Q(3,4),Q(99,100),Q(1)):
            ell=Q(1,denominator);a,b=ell*left,ell*(1-left)
            ss,tt=1/(3+alpha+b),1/(3+alpha-a);dd=tt-ss
            geom=(2*rr*rr-ss*ss-tt*tt)/(2*dd)
            eta=(tt+ss-2*rr)/dd;au,bu=rr-ss,tt-rr
            ck(geom==-rr*eta-(au*au+bu*bu)/(2*dd),'actual_mass_crossing_geometric_identity')
            ck(ell==dd/(ss*tt),'actual_mass_reciprocal_width')
            charge=ab((au*au+bu*bu)/(2*dd))*(1/ab(ell)).log()
            ck(charge<geometry,'actual_width_geometric_charge_direction')
            fixtures+=1
    out={'scope':'independently derived literal-source weighted Wilton dictionary; finite controls, not Lean',
      'program_sha256':sha(Path(__file__)),'original_input_sha256':sha(original),
      'native_source_sha256':sha(source),'finite_source_sha256':sha(finite),
      'dictionary':'T_W=p+epsJ-L-3*Avg(u^2*Phi)+2*T_G',
      'analytic_input':'Phi is absolutely continuous and Phi-prime=-W+2G a.e.; G is the complete alternating beta-weighted BM F series',
      'kappa':bd(kappa),'Gstar':bd(Gstar),'uniform_root_error':bd(root_error),
      'uniform_entropy_charge':bd(entropy),'uniform_geometric_charge':bd(geometry),
      'reused_height_sign_charge':bd(height_sign_debit),
      'reused_height_absolute_charge':bd(height_absolute_debit),
      'reused_height_window_log_prefactor':bd(log_height_prefactor),
      'crossing_constant_338_verified':True,
      'crossing_coefficient':'Aw=(2*r^2-s^2-t^2)/(2*d)=-r*eta-(au^2+bu^2)/(2*d)',
      'crossing_consequence':'|r*eta*log(1/ell)-A|<338, conditional on both original equations and the actual crossing remainder',
      'native_root_coordinate_containing_tube':[bd(ab(ulo)),bd(ab(uhi))],
      'crossing_fixtures_including_ties':fixtures,
      'actual_roots_known_to_cross':False,'height_sign_acquired':False,
      'original_pair_exclusion_claimed':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
      'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'physical_bridge_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
