"""Independent finite-cutoff cubic bound and complete original physical consumer.

Finite exact and directed support for conditional mathematics, not Lean evidence.
No newly sampled nodes; upstream signed heads are preserved unchanged.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHECKS = Counter()
def ck(ok, name):
    assert ok, name
    CHECKS[name] += 1
def rd(name): return json.loads((ROOT/name).read_text())
def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def aa(x):
    x=F(x)
    return arb(x.numerator)/x.denominator
def enc(x,n=180): return x.str(n,more=True)

def synthetic():
    """Exact bounded-prefix sources; no Bernoulli-specific cancellation assumed."""
    for K in [1,2,3,4,7,11,18,31]:
        for kind in range(5):
            X=[F(0)]+[F(((n*(kind+2)+kind)%9)-4,7) for n in range(1,K+1)]
            Z=[F(0)]+[F(((n*n+kind*n+2)%11)-5,13) for n in range(1,K+1)]
            C2,C3=max(map(abs,X)),max(map(abs,Z))
            mu=F(kind,17)
            b={n:mu+X[n]-X[n-1] for n in range(1,K+1)}
            c={n:Z[n]-Z[n-1] for n in range(1,K+1)}
            for q in map(F,['1/32','1/3','1/2','2/3','7/8','31/32','127/128']):
                g={n:n*q**n for n in range(1,K+1)}
                V=g[K]+sum((abs(g[n]-g[n+1]) for n in range(1,K)),F(0))
                ck(V==2*max(g.values())-q,'exact_unimodal_variation_with_terminal')
                ck(V<=(2*K-1)*q,'global_finite_cutoff_variation')
                weighted=sum(((b[n]-mu)*g[n] for n in g),F(0))
                partial=X[K]*g[K]+sum((X[n]*(g[n]-g[n+1]) for n in range(1,K)),F(0))
                ck(weighted==partial and abs(weighted)<=C2*V,'all_prefix_Abel_terminal_and_bound')
                sumc=sum((c[n]*q**n for n in g),F(0))
                partc=Z[K]*q**K+sum((Z[n]*(q**n-q**(n+1)) for n in range(1,K)),F(0))
                ck(sumc==partc and abs(sumc)<=C3*q,'original_c_prefix_terminal_telescope')
                mean=sum((n*q**n for n in g),F(0))
                ck(mean<=K*(K+1)*q/2,'finite_nonzero_mean_bound')
                for a in [F(-17,5),F(0),F(7,9)]:
                    D=mu*K*(K+1)/4+C2*(K-F(1,2))+abs(a)*C3/6
                    source=sum(((n*b[n]-a*c[n]/3)*q**n for n in g),F(0))
                    ck(abs(source)/2<=D*q,'literal_half_cubic_global_exact_source_bound')
                if q==F(1,32):
                    ck(K*(-aa(q).log())>1,'explicit_global_Kt_above_one')
            for ratio in [F(1,4),F(3,5),F(19,20)]:
                for L in [1,2,17,64]:
                    partial=sum((ratio**(3*k) for k in range(1,L+1)),F(0))
                    complete=ratio**3/(1-ratio**3)
                    remainder=ratio**(3*(L+1))/(1-ratio**3)
                    ck(partial+remainder==complete and partial<complete,'exact_strict_infinite_cubic_grid_tail')

def independent_budget(A,S,B):
    denom_prev,denom=0,1
    denominators=[1]; quotients=[]
    r0,r1=S,A
    while r1:
        q,r=divmod(r0,r1)
        quotients.append(q)
        denom_prev,denom=denom,q*denom+denom_prev
        denominators.append(denom)
        r0,r1=r1,r
    scale=2**160
    def up(x): return F((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    c2,c3=up(F(B,6*S*S)),F(0)
    for j,(v,vnext) in enumerate(zip(denominators,denominators[1:])):
        if v>B: break
        mult=min(quotients[j]-(j==0),B//v)
        c2+=mult*up(F(1,6*v)+F(v*v//4,v*vnext))
        c3+=mult*up(F(1,8*v*v)+F(v*v//4,2*v*vnext))
    return c2,c3

def main():
    ctx.prec=512
    synthetic()
    ctx.prec=60000
    old=rd('r738/signed_odd_left.json')
    earlier=rd('r737/signed_composite_left.json')
    prior_independent=rd('r738/review/odd_left_review.json')
    src=rd('r696/refined_source.json')
    inp=rd('r519/input.json')
    ck(digest(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input_sha256')
    for p,h in old['dependency_sha256'].items(): ck(digest(ROOT/p)==h,'all_upstream_supplier_hashes')
    ck(old['head_terms']==32 and old['last_head_j']==-122990 and old['first_strict_remaining_j']==-122994,'existing_endpoint_strict_coset')
    ck([v['j'] for v in old['nodes']]==list(range(-122866,-122991,-4)),'all32_historical_nodes_retained')
    ck(old['effective_log_spacing']=='1/90' and old['weight']=='1/360','actual_spacing_weight')
    ck(earlier['cumulative_head_terms']==224 and earlier['last_head_j']==-123460 and earlier['first_strict_remaining_j']==-123461,'LEFT224_full_remainder')
    right=rd('r735/signed_composite_right.json')
    ck(old['RIGHT96_head_retained']==right['signed_head'] and old['RIGHT96_remainder_retained']==right['selected_complete_remainder'],'RIGHT96_full_remainder')
    K=2**488
    A,S=int(inp['A']),int(inp['S'])
    yc=F(int(inp['y_num']),int(inp['y_den']))
    a=F(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==F(A,S) and a==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'phase_and_both_original_denominators')
    mu=F(1,6*S*S)
    C2,C3=independent_budget(A,S,K)
    ck(str(C2)==old['C2_K'] and str(C3)==old['C3_K'],'independent_budget_reproduces_constants')
    D=mu*K*(K+1)/4+C2*(K-F(1,2))+abs(a)*C3/6
    Dloose=mu*K*(K+1)/4+C2*K+abs(a)*C3/6
    ck(Dloose-D==C2/2 and D>0,'exact_half_unit_improvement')
    T=(arb(-122990)/360).exp()
    spacing,weight=arb(1)/90,arb(1)/360
    rho=weight*aa(D)*T**3/(3*spacing).expm1()
    loose=weight*aa(Dloose)*T**3/(3*spacing).expm1()
    ck(0<rho<loose<arb(old['selected_complete_remainder']),'strict_complete_cubic_cap_improves_prior')
    geometric=weight*(aa(mu)*T/(2*spacing.expm1())+aa(C2)*T*T/(arb(1).exp()*(2*spacing).expm1())+aa(abs(a)*C3)*T**3/(6*(3*spacing).expm1()))
    ck(arb(old['geometric_remainder']).overlaps(geometric),'previous_geometric_cap_reproduced')
    signed32=sum((arb(n['value']) for n in prior_independent['nodes']),arb(0))
    ck(signed32.overlaps(arb(old['signed_head'])),'independent_signed32_retained_without_new_nodes')
    complete_tail=signed32+arb(0,rho.upper())
    ck(complete_tail.contains(0),'remaining_full_odd_left_has_no_certified_sign')
    signed=old['retained_twelve_signed_occurrences']; untouched=old['six_untouched_components']
    ck(old['all_twenty_original_components']==src['error_components'] and len(src['error_components'])==20,'all_original_twenty_inputs')
    ck(len(signed)==12 and len(untouched)==6 and set(signed)|set(untouched)|{'source','odd_left'}==set(src['error_components']),'complete_twenty_occurrence_partition')
    sourcecenter=arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))+arb(old['LEFT224_head_retained'])+arb(old['RIGHT96_head_retained'])+signed32
    rest=sum((arb(v[1]).upper() for v in signed.values()),arb(0))+sum((arb(v).upper() for v in untouched.values()),arb(0))+arb(old['complete_composite_radius_retained']).upper()
    oldsource=sourcecenter+arb(0,(rest+arb(old['selected_complete_remainder']).upper()).upper())
    newsource=sourcecenter+arb(0,(rest+rho.upper()).upper())
    ck(oldsource.contains(newsource),'all_sources_nested_after_one_supplier_change')
    sm,phy=rd('r519/smooth.json'),rd('r558/joint_supplier.json')
    chart=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(chart['q']),int(chart['qprev'])
    U0f=F(*map(int,chart['r']))*q
    ck(U0f.denominator==1,'original_chart_integral_numerator')
    U0=int(U0f); U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,'complete_decreasing_chart_identity')
    def x(v): return (P*v+R)/(D60*v+E)
    reference=x(F(1)); shift=aa(reference-yc)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*shift<1,'reference_same_window_absolute_Y')
    ck(sm['smooth_floor_places']==4037,'entire_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(shift)*(arb(31)/2-abs(shift).log())
    def physical(s): return smooth-s+Y*shift+arb(0,green)+arb(0,transport.upper())
    oldlevel,level=physical(oldsource),physical(newsource)
    ck(oldlevel.contains(level) and level<0,'physical_subtraction_and_entire_level_nesting')
    for actual,saved in zip([oldlevel.lower(),oldlevel.upper()],old['complete_parent_level_bounds']):
        ck(abs(actual-arb(saved))<arb('1e-470'),'full_R738_parent_reproduction')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(),'uniform_left_transport_cost_below_one_e_minus300')
    rows=[]
    for v in map(F,['13/24','7/13','8/15','1/2']):
        point=x(v); distance=point-reference
        ck(distance==(1-v)/((D60*v+E)*(D60+E))>0,'full_denominator_chart_displacement')
        t=aa(distance); wc=sc+Y*aa(point-yc)
        ck(0<t<arb(1)/2 and -1<wc<1,'anchor_same_original_window_and_modulus_domain')
        omega=t*(arb(3)/2-t.log())
        lower=level.lower()+m*t-omega
        upper=level.upper()+M*t+omega
        favorable=upper-2*rho
        harg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D60*v.numerator+E*v.denominator,'unreduced_to_reduced_denominator_identity')
        rows.append({'v':str(v),'physical_displacement':enc(t),'window_coordinate':enc(wc),'level_lower':enc(lower.lower()),'level_upper':enc(upper.upper()),'uniform_left_upper':enc((upper+arb('1e-300')).upper()),'odd_left_only_favorable_certificate_lower':enc(favorable.lower()),'denominator_digits':[len(str(point.denominator)),len(str(harg.denominator))]})
    by={r['v']:r for r in rows}
    ck(arb(by['7/13']['uniform_left_upper'])<arb('-3.627e-297'),'seven_thirteenths_complete_uniform_sign')
    ck(arb(by['8/15']['level_upper'])>0 and arb(by['1/2']['odd_left_only_favorable_certificate_lower'])>0,'next_anchor_and_odd_left_only_stopping_boundary')
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'full_finite_and_reverse_uncertainty_strings_retained')
    dependencies=['r738/signed_odd_left.json','r738/review/odd_left_review.json','r737/signed_composite_left.json','r735/signed_composite_right.json','r696/refined_source.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'independent finite-cutoff cubic supplier, no new nodes; conditional complete physical consumer','program_sha256':digest(Path(__file__)),'dependency_sha256':{p:digest(ROOT/p) for p in dependencies},'C2_K':str(C2),'C3_K':str(C3),'mu':str(mu),'Dhalf':str(D),'Dloose':str(Dloose),'complete_cubic_cap':enc(rho),'looser_cubic_cap':enc(loose),'previous_geometric_cap':enc(geometric),'signed32_retained':enc(signed32,600),'complete_odd_left_bounds':[enc(complete_tail.lower()),enc(complete_tail.upper())],'complete_parent_level_bounds':[enc(level.lower()),enc(level.upper())],'point_width_ratio':enc((level.upper()-level.lower())/(oldlevel.upper()-oldlevel.lower())),'K_times_T_diagnostic_only':enc(K*T),'anchor_rows':rows,'all_twenty_original_components':old['all_twenty_original_components'],'retained_twelve_signed_occurrences':signed,'six_untouched_components':untouched,'LEFT224_head_retained':old['LEFT224_head_retained'],'LEFT224_remainder_retained':old['LEFT224_remainder_retained'],'RIGHT96_head_retained':old['RIGHT96_head_retained'],'RIGHT96_remainder_retained':old['RIGHT96_remainder_retained'],'complete_composite_radius_retained':old['complete_composite_radius_retained'],'literal_N':old['literal_N'],'retained_gap_barrier':old['retained_gap_barrier'],'both_original_equations_retained':True,'actual_roots_same_window_required':True,'new_nodes_acquired':0,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values())}
    (HERE/'cutoff_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['complete_cubic_cap','complete_odd_left_bounds','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))

if __name__=='__main__': main()
