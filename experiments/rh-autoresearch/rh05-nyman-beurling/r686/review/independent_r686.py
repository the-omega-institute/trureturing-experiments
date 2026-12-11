"""Independent current historical K448-to-K456 two-node and complete parent audit.

Finite directed execution does not verify infinite physical reconstruction,
reciprocity, valid mixed-grid quadrature or the actual same-root suppliers.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib
import json
import math
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
CHECK=Counter()
PIN={'r519/input.json':'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
     'r684/refined_source.json':'461db6345a9ae309fda82c957b569382f6a343f6438496172bacab9971e517fd'}
KEY='omitted_r606_cutoff_increment'

def ck(v,label):
    assert v,label
    CHECK[label]+=1

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def aa(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x,d=180):return x.str(d,more=True)
def tight(x):
    mid=x.mid().str(1100,radius=False,more=True)
    radius=(x.rad()+abs(x.mid()-arb(mid))).upper()+arb('1e-700')
    txt='['+mid+' +/- '+radius.str(100,radius=False,more=True)+']'
    ck(arb(txt).contains(x),'outward_full_ball_serialization')
    return txt

def load(name,p):
    spec=spec_from_file_location(name,ROOT/p);mod=module_from_spec(spec);spec.loader.exec_module(mod);return mod

def bern(x,k):
    x-=math.floor(x)
    return x*x-x+Q(1,6) if k==2 else x*x*x-Q(3,2)*x*x+x/2

def main():
    started=time.perf_counter()
    paths=('r519/input.json','r684/refined_source.json','r680/acquired_nodes.json',
           'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json',
           'r664/twenty_eight_integral_return.json','r685/shift54_return.json',
           'r501/review/scalar_flatten.py','r501/flattened_laplace.py','r632/review/independent_source.py')
    before={p:sha(ROOT/p) for p in paths}
    for p,h in PIN.items():ck(before[p]==h,'pinned_literal_input')
    scalar=load('r686_scalar','r501/review/scalar_flatten.py')
    jets=load('r686_jets','r501/flattened_laplace.py')
    prefix=load('r686_prefix','r632/review/independent_source.py')
    ctx.prec=2048
    for den in range(5,12):
        for num in range(1,den):
            if math.gcd(num,den)!=1:continue
            ph=Q(num,den)
            lo,hi=den//3,den-1
            for ac in (Q(-1),Q(-2,7)):
                for t in (arb(1)/2,arb(5)/3):
                    f=lambda n:scalar.scalar(num,den,n+1,aa(ac),lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
                    got=(f(hi)-f(lo))*t**3/720
                    direct=sum(((-n*t).exp()*aa(n*bern(n*ph,2)-ac*bern(n*ph,3)/3) for n in range(lo+1,hi+1)),arb(0))*t**3/720
                    ck(got.overlaps(direct) and abs(got-direct)<arb('1e-500'),'literal_small_B2_B3_scalar_block_endpoints')
            c2,c3=prefix.budget(ph,hi)
            for k in range(1,hi+1):
                p2=sum((bern(n*ph,2)-Q(1,6*den*den) for n in range(1,k+1)),Q(0))
                p3=sum((bern(n*ph,3) for n in range(1,k+1)),Q(0))
                ck(abs(p2)<=c2 and abs(p3)<=c3,'literal_all_prefix_budget_small_control')
    ctx.prec=8192
    inp,old,origin=map(read,paths[:3])
    ck((origin['old_bits'],origin['new_bits'],origin['j'],origin['remaining_indices'])==
       (448,456,-27568,'j>-27568'),'actual_current_historical_stage_endpoint')
    ck(old['error_components'][KEY]==origin['new_complete_tail'],'current_complete_tail_preserved_since_R680')
    ck((old['K_bits'],old['B_bits'],old['h'],old['strip_half_width'])==(496,512,'1/360','3*pi/8'),'all_original_source_geometry')
    ck(old['full_infinite_source_tail_retained'] and not old['old_coarse_complete_source_unioned_into_fine'],'fine_source_complete_not_coarse_surrogate')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']));aq=Q(int(inp['a_num']),int(inp['a_den']))
    ck(Q(A,S)==yc%1 and math.gcd(A,S)==1,'literal_reduced_original_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_original_moving_denominators')
    a=aa(aq);n0=2**448+1
    c2,c3=prefix.budget(Q(A,S),2**456)
    ck((str(c2),str(c3))==('20133983360830512803152378040756203629085784023999/365375409332725729550921208179070754913983135744','40203475588448394398984831410074561066847959890643/1461501637330902918203684832716283019655932542976'),'independent_exact_all_prefix_budget')
    ck((str(c2),str(c3))==(origin['C2'],origin['C3']),'same_original_stage_all_prefix_budgets')
    mean=Q(2**456-2**448,12*S*S)
    ck(mean>0,'positive_complete_rational_mean')
    coef=aa(c2)+aa(mean)+abs(a)*aa(c3)/(3*n0)
    def tail(j):
        T=aa(Q(j,90)).exp();ck(n0*T>3,'complete_halfline_monotone_domain')
        return coef*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    oldtail,newtail=tail(-27568),tail(-27566)
    ck(arb(old['error_components'][KEY]).contains(oldtail),'complete_old_tail_reproduced')
    ck(newtail<arb('8.65819267221798e-296'),'complete_new_tail_proposal')
    node,node2=arb(0),arb(0)
    node_records=[]
    for jj in (-27567,-27566):
        T=aa(Q(jj,90)).exp()
        sf=lambda b:scalar.scalar(A,S,2**b+1,a,lambda c:(-c*T).exp(),arb,lambda c:(-c*T).expm1())
        z=(sf(456)-sf(448))*T**3/720
        jv=lambda b:jets.extract(jets.Evaluator(2**b+1,A,S).nested(T),a)
        z2=(jv(456)-jv(448))*T**3/720
        ck(z.is_finite() and z.rad()<arb('1e-1000'),'actual_signed_scalar_node_precision')
        ck(z.overlaps(z2) and abs(z-z2)<arb('1e-1000'),'independent_scalar_and_nested_jet_agree')
        ck(Q(1,360)/Q(1,90)==Q(1,4) and Q(jj,90)==Q(4*jj,360),'historical_coordinate_weight_density_once')
        node_records.append({'j':jj,'coordinate':str(Q(jj,90)),'scalar':tight(z),'nested_jet':tight(z2)})
        node+=z;node2+=z2
    ck(abs(node)+newtail<oldtail,'two_signed_nodes_and_full_remainder_nested')
    encoded=tight(node)
    errors=dict(old['error_components']);errors[KEY]=st(newtail)
    ck(arb(errors[KEY]).contains(newtail),'new_tail_outward_serialization')
    for k,v in errors.items():
        ck(arb(v)>0,'every_analytic_component_positive')
        if k!=KEY:ck(v==old['error_components'][k],'nineteen_unmodified_strings_byte_exact')
    ck(len(errors)==20,'all_twenty_analytic_allowances')
    ctx.prec=60000
    finite_raw=arb(old['finite_grid'])+arb(encoded);finite_text=tight(finite_raw);finite=arb(finite_text)
    ck(finite.rad()>=arb(old['finite_grid']).rad(),'complete_inherited_finite_radius_retained')
    ck('baseline_reverse_conversion_allowance' in old['reconstructed_R630_parts'] and arb(old['reverse_conversion_explicit_radius'])>0,'reverse_conversion_and_finite_parts_retained')
    analytic=sum((arb(z).upper() for z in errors.values()),arb(0))
    raw=finite+arb(0,analytic.upper());source_text=tight(raw);source=raw.union(arb(source_text))
    oldanalytic=sum((arb(z).upper() for z in old['error_components'].values()),arb(0))
    oldsource=(arb(old['finite_grid'])+arb(0,oldanalytic.upper())).union(arb(old['complete_source']))
    ck(oldsource.contains(source),'complete_updated_source_nested')
    sm,phy,native,barrier,prev=map(read,paths[3:8]);cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1,'literal_unimodular_chart')
    B=5*q+q0;H=Q(34*q+7*q0,B);D13=2768313*q+569074*q0;P13=2768313*U0+569074*U1
    D54=150274198*q+30891427*q0;P54=150274198*U0+30891427*U1
    D,p=D54+D13,P54+P13;parent=Q(p,D);w=Q(31460501,153042511)
    ck(parent==(U0+U1*w)/(q+q0*w),'parent_physical_X_distinct_from_native_w')
    ck(p*D54%D==1 and P54*D13-P13*D54==-1,'full_parent_inverse_and_negative_orientation')
    Harg=(1000*parent+1)/(2001*parent+2)
    ck(len(str(D))==1464 and len(str(Harg.denominator))==4099,'both_full_original_denominator_sizes')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_4037_absolute_smooth_places')
    scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    def level(x,supplier=source):
        dx=aa(x-yc);ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_fixed_T0_window')
        er=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-supplier+Y*dx+arb(0,green)+arb(0,er.upper())
    value=level(parent);oldvalue=level(parent,oldsource)
    ck(oldvalue.contains(0) and oldvalue.contains(value),'complete_parent_nested_inside_zero_predecessor')
    ck(value<0,'complete_current_parent_strictly_negative')
    c=1-(2*arb.pi()).log()+arb.const_euler();delta=5*arb(D)/Y
    Up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    ck(delta<arb(1)/4 and Up+Kp>1,'full_parent_straddle_domain')
    window=Up+(2*arb(D)).log()-(Up+Kp).log();magnitude=-(abs(value)/2).log()
    ck(magnitude<window,'conditional_parent_straddling_excluded')
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    ac=1610868+4182937*H;bc=29675+77057*H
    inv=lambda t:(77057-aa(bc)*t)/(aa(ac)*t-4182937)
    vl,vu=inv(thi),inv(tlo)
    ck(0<tlo<thi and aa(ac)*tlo-4182937>0 and aa(ac)*thi-4182937>0,'same_original_t_inverse_both_no_pole')
    ck(0<vl<vu<1,'same_original_shift54_pair_below_one')
    oldlo,oldhi=map(arb,prev['actual_shifted_return_band'])
    ck(oldlo<vl<vu<oldhi,'new_complete_band_nested_inside_same_original_pair_band')
    ck(prev['dependency_sha256']['r684/refined_source.json']==before['r684/refined_source.json'],'same_saved_return_source_bound')
    lam0=arb(B)*(Y-2-arb(B).log())
    ck(aa(ac*Q('.05453554654447')+bc)*lam0>2**45,'actual_same_root_K54_negative_monotonicity')
    ck(arb(barrier['necessary_gap_log_lower'])>arb('3.57218044054884e4094'),'stronger_inherited_gap_retained')
    nlo,nhi=vl/(1-vl),vu/(1-vu)
    D55,P55=D54+D13,P54+P13;ac55=1640543+4259994*H
    ck(P55*D13-P13*D55==-1 and 4259994*bc-77057*ac55==-1,'next_shift55_negative_orientation_and_t_derivative')
    ck(Q(30891427+569074,150274198+2768313)==w and
       Q(30891427+2*569074,150274198+2*2768313)==Q(32029575,155810824),
       'current_and_next_native_parent_exact')
    phys=lambda z:Q(P54*z+P13,D54*z+D13)
    for k in range(1,17):
        z=Q(k,5);oldz=z/(1+z)
        ck(phys(oldz)==Q(P55*z+P13,D55*z+D13),'next_chart_same_physical_point')
        ck((4182937*oldz+77057)/(ac*oldz+bc)==(4259994*z+77057)/(ac55*z+bc),'next_chart_same_supplier_argument')
        eps=Q(k,100)
        for sgn in (-1,1):
            vv=1+sgn*eps;d=D*D*(phys(vv)-parent)
            ck(d==-sgn*eps/(1+Q(D54,D)*sgn*eps),'both_complete_parent_displacement_branches')
            ck(Q(D54,D)+1/d==-1/(sgn*eps),'negative_parent_phase_full_inverse')
        l,u=Q(k,20),Q(k+1,20);gap=phys(l)-phys(u)
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap>0 and u-l==gap*(D54*l+D13)*(D54*u+D13),'exact_original_physical_gap_both_denominators')
        ck(Q(1,2)<=N*gap<1,'literal_physical_N_unchanged')
        ck(1/(4*N*(u-l))==1/(4*N*gap*(D54*l+D13)*(D54*u+D13)),'terminal_tail_literal_N_both_denominators')
    ck(all(sha(ROOT/p)==h for p,h in before.items()),'all_predecessor_dependencies_unchanged')
    out={'scope':'independent signed historical node with complete conditional original-parent interval; no infinite bridge or Lean verification',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':before,'owner_r686_outputs_read':False,'code_sealed_before_current_owner_outputs':True,
         'node_arithmetic_bits':8192,'parent_arithmetic_bits':60000,'key':KEY,'grid_js':[-27567,-27566],'nodes':node_records,
         'weight':'1/360','old_bits':448,'new_bits':456,'C2':str(c2),'C3':str(c3),'rational_mean':str(mean),
         'correction':encoded,'nested_jet_correction':tight(node2),'old_tail':st(oldtail),'new_tail':st(newtail),
         'remaining_historical_indices':'j>-27566','error_components':errors,'finite_grid':finite_text,
         'analytic_radius':st(analytic),'complete_source':source_text,'parent_native_w':str(w),
         'physical_denominator_digits':len(str(D)),'original_H_denominator_digits':len(str(Harg.denominator)),
         'old_parent_bounds':[st(oldvalue.lower()),st(oldvalue.upper())],'parent_level_bounds':[st(value.lower()),st(value.upper())],
         'parent_sign':-1,'parent_contains_zero':False,'parent_straddle_excluded':True,
         'parent_straddle_log_window_lower':st(window.lower()),'parent_straddle_log_magnitude_upper':st(magnitude.upper()),
         'same_original_t_band':[st(tlo.lower()),st(thi.upper())],'same_original_v_band':[st(vl.lower()),st(vu.upper())],
         'same_original_side_of_parent':-1,'next_shift55_root_band':[st(nlo.lower()),st(nhi.upper())],
         'next_shift55_A_affine':['1640543+4259994H','29675+77057H'],
         'necessary_gap_log_lower':barrier['necessary_gap_log_lower'],'all_twenty_allowances_retained':True,
         'other_nineteen_strings_byte_exact':True,'both_original_equations_retained':True,'fixed_T0_changed':False,
         'literal_N_changed':False,'physical_realization_verified':False,'original_pair_excluded':False,
         'Lean_acceptance_claimed':False,'verified_metric_delta':0,'assertions':dict(CHECK),
         'total_assertions':sum(CHECK.values()),'seconds':time.perf_counter()-started}
    (HERE/'independent_r686.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','correction','new_tail','analytic_radius','parent_level_bounds',
          'same_original_v_band','next_shift55_root_band','parent_sign','parent_straddle_excluded','total_assertions','seconds')},indent=2))

if __name__=='__main__':main()
