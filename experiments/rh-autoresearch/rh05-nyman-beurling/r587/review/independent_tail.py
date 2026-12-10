"""Independent complete-tail budget and physical-root coordinate checks.

Uses Python 3.12 and python-flint. Analytic suppliers remain written mathematics.
The acquired 400-node block is consumed as an enclosure, not reevaluated in full.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
import hashlib, json, sys
from pathlib import Path
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNT=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(x,name): assert x,name;COUNT[name]+=1
def ab(q): q=Q(q);return arb(q.numerator)/q.denominator
def pair(q):return [str(q.numerator),str(q.denominator)]
def ex(v):return Q(str(v.fmpq()))
def ob(v):return [v.lower().str(100,more=True),v.upper().str(100,more=True)]
def common_cf(lo,hi):
    w=[]
    while lo>0:
        l,r=1/hi,1/lo;a,b=l.numerator//l.denominator,r.numerator//r.denominator
        if a!=b:return w,[a,b]
        w.append(a);lo,hi=l-a,r-a
    return w,None

def inputs_and_errors():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');inc=read(ROOT/'r573/incremental_source.json')
    fresh=read(ROOT/'r586/precise_grid.json');sm=read(ROOT/'r519/smooth.json')
    ck(sha(ROOT/'r519/input.json')==inc['input_sha256']==fresh['input_sha256']==sm['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
    ck(inc['program_sha256']==sha(ROOT/'r573/incremental_source.py'),'same_old_increment_program')
    ck(fresh['program_sha256']==sha(ROOT/'r586/precise_grid.py'),'same_precise_baseline_program')
    ck(inc['flat_evaluator_sha256']==fresh['evaluator_sha256']==sha(ROOT/'r501/flattened_laplace.py'),'same_evaluator')
    ck((inc['K_bits'],inc['h'],inc['left'],inc['right'],inc['split'])==(400,'1/90',24600,580,-22300),'fixed_old_grid_parameters')
    ck((fresh['K_bits'],fresh['retained_K_bits'],fresh['new_difference_nodes'])==(367,368,505),'reverse_conversion_parameters')
    ds={k:{v:ab(Q(d[v])) for v in ('C2','C3')} for k,d in inc['discrepancy'].items()}
    a=ab(Q(int(inp['a_num']),int(inp['a_den'])));s=int(inp['S']);mu=1/(6*arb(s)**2)
    ck(abs(a)<=1,'same_moving_coefficient')
    h=arb(1)/90;K=2**400;B=2**416;t=(-25000*h).exp();tr=(580*h).exp();ts=(-22300*h).exp();n=arb(2**367+1)
    err={'left':mu*t/2+ds['K']['C2']*t**2/(2*arb(1).exp())+abs(a)*ds['K']['C3']*t**3/18,
         'source':mu/K+ds['B']['C2']/(K+1)**2+ds['global']['C2']/(B+1)**2+abs(a)/3*(ds['B']['C3']/(K+1)**3+ds['global']['C3']/(B+1)**3),
         'right':arb(5)/48*(-tr).exp()/(-(-tr).expm1())*(tr**2+2*tr+2),
         'discretization':5/((2*arb.pi()**2/(3*h)).exp()-1),
         'omitted_increment':arb(5)/48*(-n*ts).exp()/(-(-ts).expm1())*(ts**2+2*ts/n+2/n**2)}
    ck(n*ts>=3,'complete_omitted_block_monotonicity_domain')
    for k,v in err.items():
        if k!='left': ck(arb(inc['error_components'][k]).contains(v),'unchanged_complete_error_recomputed')
    ck(err['left']<arb('4.625e-241'),'new_left_debit')
    M=arb.pi()**2/36
    ck((550+521*arb(2).log())/2-arb(2).log()+1+3*M/4<457,'full_half_cylinder_gprime_debit_below457')
    total=sum((v.upper() for v in err.values()),arb(0))
    ck(total<arb('7.918e-240'),'complete_analytic_debit')
    # The first saved finite enclosure already carries the reverse omission;
    # independently union its printed component reconstruction to retain rounding.
    finite=arb(fresh['finite_grid_enclosure'])
    recovered=arb(read(ROOT/'r519/review/source704.json')['finite_approx'])+arb(fresh['signed_finite_correction'])+arb(0,arb(fresh['omitted_grid_difference_radius']).upper())
    ck(finite.overlaps(recovered),'independent_reverse_conversion_overlaps')
    finite=finite.union(recovered)
    correction=sum((arb(v) for v in inc['parts'].values()),arb(0))/90
    ck(arb(inc['grid_correction']).contains(correction),'all_old_correction_components_retained')
    for j in range(-25000,581):
        old=int(-24600<=j<=580);add=int(-25000<=j<=-24601)
        ck(old+add==1,'exact_finite_new_block_grid_partition')
    return inp,inc,fresh,sm,err,total,finite+correction

def root_geometry(inp,sm,source):
    scale=arb(10)**sm['smooth_floor_places']
    sv=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    anchor=sv-source+arb(0,green)
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    y=Q(int(inp['y_num']),int(inp['y_den']));integer=int(inp['chart_integer'])
    def value(point):
        delta=ab(point-y);dist=abs(delta)
        ck(dist<1 and dist>0,'small_positive_transport_distance')
        ck(abs(arb(sm['original_window_coordinate'])+Y*delta)<1,'same_physical_supplier_domain')
        allow=14*dist+dist*(-dist.log()+arb(3)/2)
        return anchor+Y*delta+arb(0,allow.upper()),allow
    geo=read(ROOT/'r519/anchor_exclusion.json')
    p,pp,q,qp=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    qc,rc,pn,pv=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev'))
    s=Q(253213163,1337468359);z=(1+s)/(2+s);chart=(p+pp*z)/(q+qp*z)
    star=integer+(pn+pv*chart)/(qc+rc*chart);rad=Q(1,2*star.denominator**2)
    fs,_=value(star);spread=14-ab(6*rad).log()+arb(3)/2
    ck(Y.lower()>spread,'root_tube_positive_slope_denominators')
    l=(-fs.upper()/(Y.upper()+spread)/ab(rad)).lower();r=(-fs.lower()/(Y.lower()-spread)/ab(rad)).upper()
    ck(6<l<r<14,'same_inherited_six_to_fourteen_domain')
    lo,hi=star+ex(l)*rad,star+ex(r)*rad
    word,unresolved=common_cf(lo-integer,hi-integer)
    old=read(ROOT/'r586/signed_cut.json')
    oldlo,oldhi=(Q(int(x[0]),int(x[1])) for x in old['new_original_root_band'])
    ck(oldlo<=lo<hi<=oldhi,'new_band_refines_previous_original_root_band')
    p0,p1,q0,q1=1,0,0,1
    for a in word:p0,p1,q0,q1=p1,a*p1+p0,q1,a*q1+q0
    cen=integer+Q(p1,q1);v,allow=value(cen);C=(2*arb.pi()).log()-arb.const_euler()-1
    pjet=(-1)**len(word)*q1*(Y+arb(0,(14+arb(q1).log()+2).upper()))-C
    D=arb(q1)**3*v
    tail=lambda x:((x-integer)*q0-p0)/(p1-(x-integer)*q1)
    tl,tr=sorted((tail(lo),tail(hi)))
    return {'root_band':[pair(lo),pair(hi)],'root_width':ob(ab(hi-lo)),
            'contraction_from_previous':ob(ab((oldhi-oldlo)/(hi-lo))),
            'common_cf_length':len(word),'new_common_digits_after2781':word[2781:],
            'unresolved_next_digit_range':unresolved,'resolved_center_denominator_bits':q1.bit_length(),
            'resolved_center_full_denominator':str(q1),'resolved_center':pair(cen),
            'resolved_center_F':ob(v),'resolved_center_D':ob(D),'resolved_center_p':ob(pjet),
            'resolved_center_transport':ob(allow),'next_tail':ob(ab(tl).union(ab(tr))),
            'source_radius':ob(source.rad()),'Green':ob(green),
            'original_pair_exclusion_claimed':False},value,word

def fan_screen(inp,geom,value,word):
    if len(word)<2782:return {'status':'new_even_cut_not_resolved'}
    ds=word[:2782]
    p0,p1,q0,q1=1,0,0,1
    for a in ds:p0,p1,q0,q1=p1,a*p1+p0,q1,a*q1+q0
    integer=int(inp['chart_integer']);cut=integer+Q(p1,q1);alpha=Q(q0,q1)
    ck(cut.denominator==q1,'new_even_cut_full_reduced_denominator')
    ck(p0*q1-p1*q0==1,'new_even_cut_positive_orientation')
    fcut,allow=value(cut);D=arb(q1)**3*fcut
    Y=arb(read(ROOT/'r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    pjet=q1*(Y+arb(0,(14+arb(q1).log()+2).upper()))-C
    ck(pjet>458,'new_even_cut_full_half_cylinder_monotonicity')
    value(cut+Q(1,2*q1*q1))
    ck(Q(1,2)/(1-alpha/2)<1,'full_half_segment_inside_new_even_cylinder')
    lo,hi=(Q(int(v[0]),int(v[1])) for v in geom['root_band'])
    wl,wh=q1*q1*(lo-cut),q1*q1*(hi-cut)
    ck(0<wl<wh<1/(1+alpha),'whole_original_root_band_inside_actual_ordered_cylinder')
    roots_inside_half=wh<Q(1,2)
    tl,tr=1/wh-alpha,1/wl-alpha
    nlow,nhigh=tl.numerator//tl.denominator,tr.numerator//tr.denominator
    choices={1,2,max(2,nlow),max(2,nhigh),max(2,nlow+1),max(2,nhigh+1)}
    samples={}
    for n in sorted(choices):
        center=cut+Q(1,q1*(n*q1+q0));cq=n*q1+q0
        ck(center.denominator==cq,'fan_child_full_reduced_denominator')
        fv,al=value(center);R=ab(n+alpha);dn=arb(cq)**3*fv
        samples[n]={'F':ob(fv),'D':ob(dn),'E':ob(arb(q1)**3*fv),
                    'p_upper':ob(-cq*(Y-14-arb(cq).log()-2)-C),'F_sign':1 if fv>0 else -1 if fv<0 else 0,
                    'minus_D_above_one':bool(-dn>1)}
    nzeros=[n for n,v in samples.items() if n>=2 and v['F_sign']==-1 and n-1 in samples and samples[n-1]['F_sign']==1]
    out={'new_even_prefix_length':2782,'new_even_prefix_suffix':ds[-3:],
         'alpha':ob(ab(alpha)),'cut':pair(cut),'q_bits':q1.bit_length(),
         'D_cut':ob(D),'p_cut':ob(pjet),'root_next_digit_range':[nlow,nhigh],'root_band_inside_half_cylinder':roots_inside_half,
         'samples':samples,'all_fan_slab_excluded':False,
         'original_pair_excluded':False,'terminal_negative_orientation_p':ob(-pjet-2*C)}
    if nzeros:
        ck(len(nzeros)==1,'unique_signed_sample_crossing')
        n0=nzeros[0]
        ck(samples[1]['F_sign']==1,'n1_direct_positive_without_half_modulus')
        ck(samples[n0]['minus_D_above_one'],'first_negative_normalized_residual_large')
        ck(D<0 and -D>1 and -pjet-2*C<0,'separate_terminal_one_opposite_orientation_excluded')
        out.update(first_strict_negative_index=n0,all_fan_slab_excluded=True)
        d=-D;scale=10**8
        lindex=int(((pjet.lower()/d.upper()).lower()*scale).floor().unique_fmpz())
        rindex=int(((pjet.upper()/d.lower()).upper()*scale).ceil().unique_fmpz())
        rl,rr=arb(lindex)/scale,arb(rindex)/scale
        def gbox(R):return (pjet+R.log())/R-M/R**3+arb(0,((arb(1621)/4+arb(521)/2*R.log())/R**2).upper())
        if rl>=2:
            ck(gbox(rl)>d and gbox(rr)<d,'complete_joint_continuous_crossing_bracket')
            theta=ab(n0+alpha)-(rl+rr)/2+arb(0,((rr-rl)/2).upper())
            ck(theta>0 and theta<=1,'strict_next_integer_phase')
            out['continuous_R0']=[ob(rl),ob(rr)];out['theta']=ob(theta)
        else:
            # Beyond w=1/2, use the original physical supplier directly.
            # Complete source amplitude gives E(R) in q^3 F(x(R))+[-2M/R^3,0].
            ck(rl>ab(1+alpha),'direct_crossing_bracket_in_ordered_cylinder')
            frl,_=value(cut+Q(scale,lindex*q1*q1))
            frr,_=value(cut+Q(scale,rindex*q1*q1))
            elower=(arb(q1)**3*frl).lower()-2*M/rl**3
            eupper=(arb(q1)**3*frr).upper()
            ck(elower>0 and eupper<0,'direct_complete_source_crossing_endpoint_signs')
            theta=ab(n0+alpha)-(rl+rr)/2+arb(0,((rr-rl)/2).upper())
            ck(theta>0 and theta<=1,'one_bracketed_crossing_phase')
            out['direct_physical_crossing_existence']={
                'R_bracket':[ob(rl),ob(rr)],'theta_one_bracketed_crossing':ob(theta),
                'left_E_lower':ob(elower),'right_E_upper':ob(eupper),
                'complete_source_deficit_bounds':'0<=M-Phi<=2M',
                'unique_crossing_claimed':False,'all_crossings_in_bracket_claimed':False,
                'half_cylinder_derivative_extrapolation_used':False}

    return out

def main():
    inp,inc,fresh,sm,errors,total,base=inputs_and_errors()
    out={'scope':'independent directed supporting checks of written suppliers; not Lean',
         'program_sha256':sha(Path(__file__)),'errors':{k:ob(v) for k,v in errors.items()},
         'complete_analytic_radius':ob(total),'old_left_replaced_not_added':True,
         'reverse_omission_retained_inside_finite':True,'exact_new_nodes':400,
         'fixed_T0_both_root_equations_literal_N_preserved':True,
         'Lean_verification_claimed':False,'verified_metric_delta':0}
    if len(sys.argv)>1:
        acquired=Path(sys.argv[1]);d=read(acquired)
        out['new_acquisition_sha256']=sha(acquired)
        ck(d['input_sha256']==sha(ROOT/'r519/input.json'),'new_acquisition_same_original_input')
        ck(d['old_completed_source_sha256']==sha(ROOT/'r573/incremental_source.json'),'new_acquisition_old_correction_provenance')
        ck(d['precise_original_grid_sha256']==sha(ROOT/'r586/precise_grid.json'),'new_acquisition_precise_finite_provenance')
        ck(d['evaluator_sha256']==sha(ROOT/'r501/flattened_laplace.py'),'new_acquisition_literal_evaluator_provenance')
        ck((d['K_bits'],d['h'],d['left'],d['right'],d['new_nodes'],d['first_new_index'],d['last_new_index'])==(400,'1/90',25000,580,400,-25000,-24601),'exact_new_grid_contract')
        ck(d['resumed_nodes']==0,'new_block_single_completed_acquisition')
        ck(arb(d['extension']).overlaps(arb(d['extension_unweighted_sum'])/90),'new_block_weight_normalization')
        for row in read(HERE/'selected_nodes.json')['rows']:
            ck(arb(d['selected_literal_node_balls'][str(row['j'])]).overlaps(arb(row['independent_scalar'])),'new_acquisition_nodes_match_independent_scalar')

        out['acquisition_fields']=sorted(d)
        # Field selection must be set after inspecting the actual producer contract.
        if 'extension' not in d:raise KeyError('extension')
        block=arb(d['extension'])
        finite=base+block
        ck(arb(d['finite_grid']).overlaps(finite),'independent_new_finite_reconstruction_overlaps')
        for name,bound in errors.items():
            ck(arb(d['error_components'][name]).contains(bound),'all_new_producer_analytic_components_checked')
        source=finite+arb(0,total.upper())
        ck(arb(d['complete_source']).overlaps(source),'independent_complete_source_reconstruction_overlaps')
        source=source.union(arb(d['complete_source']))
        geom,value,word=root_geometry(inp,sm,source);out['actual_original_geometry']=geom
        out['independent_new_even_fan']=fan_screen(inp,geom,value,word)
    a=arb(1)/2**30; D=-a/8; pjet=1+a.log();u=arb(2).exp()*a;M=arb.pi()**2/36
    ck(a<arb(1)/2**24 and u<arb(1)/2,'synthetic_complete_source_cylinder_domain')
    ck(D<0 and -D/a==arb(1)/8,'synthetic_middle_slab_fails')
    ck(D+a-M*a**3>0,'synthetic_literal_source_positive_middle_margin')
    ck(D-u+M*u**3<0,'synthetic_literal_source_negative_outer_margin')
    out['middle_slab_necessity_obstruction']={'scope':'literal complete Phi with synthetic affine J; not unchanged physical fixed-T0 family or all-fan nonimplication',
         'a':'2^-30','p':'1+log(a)','D':'-a/8','minus_D_over_a':'1/8',
         'negative_at_zero':ob(D),'positive_at_a_lower':ob(D+a-M*a**3),
         'negative_at_exp2a_upper':ob(D-u+M*u**3),
         'two_roots_from_complete_continuity_and_IVT':True,
         'original_pair_or_all_fan_nonimplication_claimed':False}
    out['counts']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    path=HERE/('independent_consumed.json' if len(sys.argv)>1 else 'independent_pre.json')
    path.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='actual_original_geometry'},indent=2))
    if 'actual_original_geometry' in out:print(json.dumps({k:v for k,v in out['actual_original_geometry'].items() if k not in ('root_band','resolved_center','resolved_center_full_denominator')},indent=2))
if __name__=='__main__':main()
