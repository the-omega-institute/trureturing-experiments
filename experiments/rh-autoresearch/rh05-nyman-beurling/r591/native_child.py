"""Recovered-cutoff original-height tube and signed complete-cylinder descendants.

Reuses the R590 physical consumer with unchanged literal analytic suppliers.

Python >=3.12, python-flint. Written physical suppliers, no Lean acceptance.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNTS=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(x,n):assert x,n;COUNTS[n]+=1
def ball(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def exact(x):return Q(str(x.fmpq()))
def pair(x):return [str(x.numerator),str(x.denominator)]
def outer(x):return [x.lower().str(100,more=True),x.upper().str(100,more=True)]
def common_cf(lo,hi):
    ds=[]
    while lo>0:
        lo,hi=1/hi,1/lo
        a,b=lo.numerator//lo.denominator,hi.numerator//hi.denominator
        if a!=b:return ds,[a,b]
        ds.append(a);lo-=a;hi-=a
    return ds,None

def main():
    ctx.prec=22000
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    geo=read(ROOT/'r519/anchor_exclusion.json');fresh=read(HERE/'refined_source.json')
    previous=read(ROOT/'r590/native_child.json');phys=read(ROOT/'r558/joint_supplier.json')['physical']
    check(sha(ROOT/'r519/input.json')==sm['input_sha256']==fresh['input_sha256']==previous['input_sha256'], 'same_input')
    check(fresh['program_sha256']==sha(HERE/'refine_source.py'),'fresh_program')
    check(fresh['node_counts']=={'recovered_r588_cutoff_difference':34} and fresh['K_bits']==416 and fresh['B_bits']==432 and fresh['h']=='1/90','same_source_refined_frequency_and_grid')
    analytic=sum((arb(v).upper() for v in fresh['error_components'].values()),arb(0))
    source=arb(fresh['finite_grid'])+arb(0,analytic.upper())
    source=source.union(arb(fresh['complete_source']))
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Fanchor=smooth-source+arb(0,green)
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    omega=lambda h:h*(-h.log()+arb(3)/2)
    def value(x):
        h=ball(abs(x-yc));return Fanchor+Y*ball(x-yc)+arb(0,(14*h+omega(h)).upper())
    def domain(x):return abs(arb(sm['original_window_coordinate'])+Y*ball(x-yc))<1
    qc,rc,pn,pv,integer=(int(inp[k]) for k in ('chart_q','chart_r','chart_P','chart_Pprev','chart_integer'))
    p0,pp0,q0,qp0=map(int,geo['surviving_root_candidate_odd_chart']['matrix'])
    z=(1+Q(253213163,1337468359))/(2+Q(253213163,1337468359))
    chart=(p0+pp0*z)/(q0+qp0*z);star=integer+(pn+pv*chart)/(qc+rc*chart)
    radius=Q(1,2*star.denominator**2);spread=14-ball(6*radius).log()+arb(3)/2
    check(domain(star),'same_original_star_in_physical_domain')
    check(Y.lower()>spread,'positive_root_tube_denominators')
    Fs=value(star)
    loR=(-Fs.upper()/(Y.upper()+spread)/ball(radius)).lower()
    hiR=(-Fs.lower()/(Y.lower()-spread)/ball(radius)).upper()
    check(6<loR<hiR<14,'same_original_localization_box')
    low,high=star+exact(loR)*radius,star+exact(hiR)*radius
    oldlow,oldhigh=(Q(int(a),int(b)) for a,b in previous['original_root_band'])
    check(oldlow<low<high<oldhigh,'nested_original_root_tube')
    check(domain(low) and domain(high),'whole_new_root_tube_in_physical_domain')
    ds,unresolved=common_cf(low-integer,high-integer)
    oldds,_=common_cf(oldlow-integer,oldhigh-integer)
    check(ds[:len(oldds)]==oldds,'complete_previously_acquired_word_preserved')
    check(len(ds)>=2781 and ds[2779:2781]==[3,5],'same_original_three_five_child')
    C=(2*arb.pi()).log()-arb.const_euler()-1;M=arb.pi()**2/36
    check(0<C<arb(1)/3 and 0<M<arb(7)/25,'literal_complete_source_constants')
    centers=[];pp,p,qp,q=1,0,0,1;even=None
    for index,digit in enumerate(ds,1):
        pp,p,qp,q=p,digit*p+pp,q,digit*q+qp
        if index==2779:q575=q
        if index<2781:continue
        epsilon=(-1)**index;r=integer+Q(p,q);alpha=Q(qp,q)
        check(r.denominator==q,'full_physical_convergent_denominator')
        check(pp*q-p*qp==epsilon,'literal_convergent_orientation')
        u0,u1=sorted((epsilon*q*q*(low-r),epsilon*q*q*(high-r)))
        check(0<u0<u1<1,'whole_root_band_on_same_cylinder_side')
        check(u1/(1-alpha*u1)<1,'whole_root_band_inside_convergent_cylinder')
        check(domain(r),'center_in_original_domain')
        F=value(r);D=arb(q)**3*F
        slope=epsilon*q*(Y+arb(0,(14+arb(q).log()+2).upper()))-C
        slab_excluded=(D>0) or (slope<0 and -D>1)
        row={'stage':index,'digit':digit,'epsilon':epsilon,'denominator_bits':q.bit_length(),
            'r':pair(r),'q':str(q),'qprev':str(qp),'alpha':outer(ball(alpha)),
            'F':outer(F),'D':outer(D),'p':outer(slope),'u_root':outer(ball(u0).union(ball(u1))),
            'V_root':outer(ball(1/u1).union(ball(1/u0))),
            'center_slab_excluded_by_signed_size':bool(slab_excluded),
            'all_original_roots_excluded':False}
        centers.append(row)
        if epsilon==1:even=(index,r,q,qp,alpha,D,slope)
    # R575's complete-source secant consumer, applied to the SAME pair
    # inside the newly acquired common cylinder. Literal N is untouched.
    def gap_barrier(den):
        Pj=(2*arb(den)).log()+4*(C+1)+4+44*M
        return arb(den)*(Y-14-Pj)-arb(3)/2-3*M
    gap_den=q
    new_gap=gap_barrier(gap_den);old_gap=gap_barrier(q575)
    check(new_gap.lower()>old_gap.upper(),'same_original_pair_gap_barrier_strengthened')
    prior_gap=arb(previous['complete_source_gap_barrier'][0]).union(arb(previous['complete_source_gap_barrier'][1]))
    check(gap_den>=int(previous['gap_barrier_full_denominator']) and (new_gap.overlaps(prior_gap) or new_gap.lower()>prior_gap.upper()),'prior_all_pair_gap_barrier_preserved')
    fan={}
    if even:
        stage,r,q,qp,alpha,D,slope=even
        check(domain(r+Q(1,2*q*q)),'whole_even_half_cylinder_in_physical_domain')
        check(Q(1,2)/(1-alpha/2)<1,'whole_even_half_cylinder_in_ordered_cylinder')
        # For all w<=1/2, Omega increases; log(2)-1-3M/4 > -1.
        check((550+521*arb(2).log())/2<456,'half_cylinder_derivative_oscillation')
        check(arb(2).log()-1-3*M/4>-1,'half_cylinder_smooth_remainder')
        m=slope-457;check(m>1,'complete_integer_envelope_derivative_positive')
        u0,u1=sorted((q*q*(low-r),q*q*(high-r)))
        Vlo,Vhi=1/u1,1/u0
        nlo=max(2,int(Vlo-alpha));nhi=max(nlo,int(Vhi-alpha)+2)
        check(nhi-nlo<100,'acquired_fan_crossing_window_is_bounded')
        sampled={};nfirst=None
        for n in range(max(2,nlo-1),nhi+1):
            child=r+Q(1,q*(n*q+qp));Qchild=n*q+qp;R=ball(n+alpha)
            check(child.denominator==Qchild,'sampled_child_full_denominator')
            check(domain(child),'sampled_child_in_same_physical_domain')
            F=value(child);Dn=arb(Qchild)**3*F
            w=1/R
            gp=slope+R.log()-1-3*M*w*w+arb(0,(w*(550+521*R.log())).upper())
            pc=-R*gp-C
            sign=1 if F>0 else -1 if F<0 else 0
            sampled[str(n)]={'F':outer(F),'D':outer(Dn),'p':outer(pc),'sign':sign,
                'slab_excluded':bool(Dn>0 or (pc<0 and -Dn>1))}
            if sign==-1 and nfirst is None and (n==2 or sampled.get(str(n-1),{}).get('sign')==1):nfirst=n
        fan={'even_stage':stage,'D_cut':outer(D),'p_cut':outer(slope),
            'm_half_cylinder':outer(m),'samples':sampled,'first_negative_index':nfirst,
            'all_n_ge_two_slab_excluded':bool(nfirst is not None and sampled[str(nfirst)]['slab_excluded']),
            'terminal_one_center_slab_excluded':bool(D>=0 or (-slope-2*C<0 and -D>1)),
            'original_root_exclusion_claimed':False}
        # The n=1 endpoint lies beyond the half-cylinder derivative scope.
        # Acquire its actual value and negative-side slope directly instead.
        c1=r+Q(1,q*(q+qp));Q1=q+qp
        check(c1.denominator==Q1 and domain(c1),'n_one_full_denominator_and_physical_domain')
        F1=value(c1);D1=arb(Q1)**3*F1
        p1=-Q1*(Y+arb(0,(14+arb(Q1).log()+2).upper()))-C
        fan['n_one']={'F':outer(F1),'D':outer(D1),'p_negative_side':outer(p1),
            'slab_excluded':bool(D1>0 or (p1<0 and -D1>1)),
            'half_cylinder_derivative_bound_used':False}
        fan['all_n_ge_one_slab_excluded']=bool(fan['all_n_ge_two_slab_excluded'] and fan['n_one']['slab_excluded'])
        if D<0:
            d=-D
            # These ratios propose points only. At w>1/2 the inherited
            # derivative modulus cannot justify an integrated crossing bound.
            precision=10**8
            ia=int(((slope.lower()/d.upper()).lower()*precision).floor().unique_fmpz())
            ib=int(((slope.upper()/d.lower()).upper()*precision).ceil().unique_fmpz())
            Ra,Rb=arb(ia)/precision,arb(ib)/precision
            def complete_envelope_bounds(Rexact):
                w=1/Rexact;x=r+w/Q(q*q)
                check(w/(1-alpha*w)<1 and domain(x),'crossing_points_in_complete_original_cylinder')
                physical=arb(q)**3*value(x)
                # M-Phi >=0 termwise and <=2M by the complete amplitude bound.
                return physical-2*M*ball(w)**3,physical
            lowera,uppera=complete_envelope_bounds(Q(ia,precision))
            lowerb,upperb=complete_envelope_bounds(Q(ib,precision))
            initial_bracket_pass=bool(lowera>0 and upperb<0)
            fan['candidate_bracket_check']={'initial_ratio_candidate_certified':initial_bracket_pass,
                'initial_R':[str(Q(ia,precision)),str(Q(ib,precision))],
                'initial_left_lower':outer(lowera),'initial_right_upper':outer(upperb)}
            # p/d proposes points; actual signed physical values certify them.
            # Expand the rational candidate when it fails the actual enclosure.
            if not initial_bracket_pass:
                ia=ia*99//100;ib=-((-ib*101)//100)
                Ra,Rb=arb(ia)/precision,arb(ib)/precision
                lowera,uppera=complete_envelope_bounds(Q(ia,precision))
                lowerb,upperb=complete_envelope_bounds(Q(ib,precision))
            check(lowera>0 and upperb<0,'direct_complete_physical_crossing_signs')
            fan['some_continuous_R0_bracket']=[str(Q(ia,precision)),str(Q(ib,precision))]
            fan['crossing_point_envelope_bounds']={'R_left_E_lower':outer(lowera),'R_right_E_upper':outer(upperb)}
            fan['crossing_derived_from_direct_physical_signs']=True
            fan['unique_continuous_crossing_claimed']=False
            fan['half_cylinder_modulus_used_at_crossing']=False
            if nfirst:
                theta=ball(nfirst+alpha)-(Ra+Rb)/2+arb(0,((Rb-Ra)/2).upper())
                fan['phase_of_some_bracketed_crossing_theta']=outer(theta)
    fixed=next(v for v in previous['centers'] if v['stage']==2787)
    fixed_c=Q(int(fixed['r'][0]),int(fixed['r'][1]))
    fixed_q,fixed_qp=int(fixed['q']),int(fixed['qprev'])
    fixed_alpha=Q(fixed_qp,fixed_q);phase_u=Q(fixed_q,4*fixed_q+fixed_qp)
    phase_Q=4*fixed_q+fixed_qp
    c4=fixed_c-Q(1,fixed_q*phase_Q)
    check(c4.denominator==phase_Q and fixed_c.denominator==fixed_q,'fixed_phase_four_full_physical_denominators')
    check(fixed_q**2*(fixed_c-c4)==phase_u,'fixed_phase_four_coordinate_identity')
    check(domain(c4),'fixed_phase_four_in_original_physical_domain')
    F4=value(c4)
    fixed_ul,fixed_ur=sorted((fixed_q**2*(fixed_c-low),fixed_q**2*(fixed_c-high)))
    check(Q('0.1925573')<fixed_ul<fixed_ur<Q('0.2325078'),'same_fixed_odd_center_domain_retained')
    phase_lo,phase_hi=1/fixed_ur-fixed_alpha,1/fixed_ul-fixed_alpha
    fl=fixed_ur<phase_u;fr=phase_u<fixed_ul
    sign=1 if F4>0 else -1 if F4<0 else 0
    branch='both_phase_gt_4' if fl else 'both_phase_lt_4' if fr else 'unresolved'
    check(sign!=0,'fixed_phase_four_height_sign_resolved')
    check(fl or fr,'both_original_roots_on_same_phase_four_side')
    check(not (low<=c4<=high),'fixed_phase_four_outside_new_original_tube')
    fixed_phase={'stage':2787,'phase':4,'full_denominator_bits':phase_Q.bit_length(),
        'full_denominator':str(phase_Q),'center':pair(c4),'normalized_center':outer(ball(phase_u)),
        'F_at_phase_four':outer(F4),'sign':sign,'u_original_roots':outer(ball(fixed_ul).union(ball(fixed_ur))),
        'phase_original_roots':outer(ball(phase_lo).union(ball(phase_hi))),
        'branch':branch,'center_in_root_tube':False,'actual_root_crossing_excluded':True,
        'original_pair_excluded':False}
    # Keep the original stage-2792 test point fixed even if more digits
    # have become common. A new latest fan must not silently replace it.
    old_even=next(v for v in previous['centers'] if v['stage']==2792)
    r_even=Q(int(old_even['r'][0]),int(old_even['r'][1]))
    qe,qpe=int(old_even['q']),int(old_even['qprev']);ae=Q(qpe,qe)
    check(r_even.denominator==qe,'fixed_stage2792_full_denominator')
    fixed_samples={}
    for n in range(1,7):
        qn=n*qe+qpe;cn=r_even+Q(1,qe*qn)
        check(cn.denominator==qn and domain(cn),'fixed_stage2792_child_full_denominator_and_domain')
        Fn=value(cn);Dn=arb(qn)**3*Fn
        pn=-qn*(Y+arb(0,(14+arb(qn).log()+2).upper()))-C
        sn=1 if Fn>0 else -1 if Fn<0 else 0
        fixed_samples[str(n)]={'center':pair(cn),'q':str(qn),'q_bits':qn.bit_length(),
            'F':outer(Fn),'D':outer(Dn),'negative_side_p':outer(pn),'sign':sn,
            'center_slab_excluded':bool(Dn>0 or (pn<0 and -Dn>1))}
    ue0,ue1=sorted((qe*qe*(low-r_even),qe*qe*(high-r_even)))
    fixed_phase_lo,fixed_phase_hi=1/ue1-ae,1/ue0-ae
    fixed_stage2792={'stage':2792,'r':pair(r_even),'q':str(qe),'qprev':str(qpe),
        'alpha':outer(ball(ae)),'samples':fixed_samples,
        'root_u':outer(ball(ue0).union(ball(ue1))),
        'root_reciprocal_phase':outer(ball(fixed_phase_lo).union(ball(fixed_phase_hi))),
        'fourth_center_is_fixed_original_point':True,
        'fourth_center_sign':fixed_samples['4']['sign'],
        'first_strictly_negative_sample':next((n for n in range(1,7) if fixed_samples[str(n)]['sign']==-1),None),
        'original_pair_excluded':False}
    out={'scope':'directed conditional native acquisition; not Lean',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'input_sha256':sha(ROOT/'r519/input.json'),'previous_band_sha256':sha(ROOT/'r590/native_child.json'),
        'original_root_band':[pair(low),pair(high)],'band_width':outer(ball(high-low)),
        'old_band_width':outer(ball(oldhigh-oldlow)),'contraction':outer(ball((oldhigh-oldlow)/(high-low))),
        'new_common_cf_length':len(ds),'new_common_digits_after_2792':ds[2792:],'new_common_digits_after_2787':ds[2787:],
        'unresolved_next_digit_range':unresolved,'complete_source_radius':outer(source.rad()),
        'source_cutoff_fraction':outer(arb(fresh['error_components']['source'])/analytic),
        'best_possible_left_only_improvement':outer(analytic/(analytic-arb(fresh['error_components']['left']))),
        'centers':centers,'next_full_fan':fan,'fixed_stage2792':fixed_stage2792,'fixed_phase_four':fixed_phase,
        'complete_source_gap_barrier':outer(new_gap),
        'gap_barrier_common_stage':len(ds),'gap_barrier_full_denominator':str(gap_den),
        'r575_gap_barrier':outer(old_gap),'gap_barrier_ratio_to_r575':outer(new_gap/old_gap),
        'both_original_root_equations_and_literal_N_preserved':True,
        'original_root_exclusion_claimed':False,'Lean_verification_claimed':False,
        'verified_metric_delta':0,'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'native_child.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('original_root_band','centers','next_full_fan')},indent=2))
    for row in centers: print(json.dumps({k:v for k,v in row.items() if k not in ('r','q','qprev')}))
    print(json.dumps(fan,indent=2))
if __name__=='__main__':main()
