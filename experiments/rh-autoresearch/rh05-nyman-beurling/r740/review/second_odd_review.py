"""Independent original-source supplier replacement and endpoint reconstruction.

The finite tests do not verify the universal original-prefix premises.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
checks=Counter()
def ok(p,label):
    assert p,label
    checks[label]+=1
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ball(f):
    f=F(f); return arb(f.numerator)/f.denominator
def enc(x): return x.str(190,more=True)

# Rational controls use r=exp(-t) directly to exercise every finite endpoint.
ctx.prec=512
for K in range(1,21):
    for shape in range(5):
        X=[F(0)]+[F((n*n+shape*n)%7-3,4) for n in range(1,K+1)]
        Z=[F(0)]+[F((-1)**(n+shape)*(n%5),5) for n in range(1,K+1)]
        mu,a=F(3,19),F(-11,7)
        C2,C3=max(map(abs,X)),max(map(abs,Z))
        D=mu*K*(K+1)/4+C2*(K-F(1,2))+abs(a)*C3/6
        for r in map(F,['1/100','1/5','1/2','9/10','999/1000']):
            g=[F(0)]+[n*r**n for n in range(1,K+1)]
            variation=g[-1]+sum((abs(g[n]-g[n+1]) for n in range(1,K)),F(0))
            ok(variation==2*max(g[1:])-r,'unimodal_complete_terminal_variation')
            ok(variation<=(2*K-1)*r,'global_cutoff_variation_bound')
            direct=sum(((X[n]-X[n-1])*g[n] for n in range(1,K+1)),F(0))
            byparts=X[K]*g[K]+sum((X[n]*(g[n]-g[n+1]) for n in range(1,K)),F(0))
            ok(direct==byparts and abs(direct)<=C2*variation,'original_prefix_finite_Abel')
            cpart=sum(((Z[n]-Z[n-1])*r**n for n in range(1,K+1)),F(0))
            ok(abs(cpart)<=C3*r,'complete_c_prefix_telescope')
            total=sum(((n*(mu+X[n]-X[n-1])-a*(Z[n]-Z[n-1])/3)*r**n for n in range(1,K+1)),F(0))/2
            ok(abs(total)<=D*r,'half_cubic_full_source_bound')

ctx.prec=60000
old=rd('r739/cubic_tail.json'); bank=rd('r659/refined_source.json'); src=rd('r696/refined_source.json')
inp=rd('r519/input.json'); sm=rd('r519/smooth.json'); phy=rd('r558/joint_supplier.json')
chart=rd('r611/native_child.json')['centers'][-1]
for p,h in old['dependency_sha256'].items(): ok(sha(ROOT/p)==h,'inherited_direct_dependency_sha256')
ok(old['program_sha256']==sha(ROOT/'r739/cubic_tail.py'),'inherited_program_hash')
ok(bank['actual_integrand_K_bits']==488 and bank['weight']=='1/360','actual_historical_cutoff_weight')
rows=[n for n in bank['nodes'] if n['bank']=='second_odd_left']
ok([n['j'] for n in rows]==list(range(-122985,-121836,2)),'existing575_bank_exact_no_reacquisition')
for row in rows:
    ok(F(row['coordinate'])==F(row['j'],360) and row['weight']=='1/360','all575_coordinate_weights')
ok(bank['complete_remaining_tails']['second_odd_left']==src['error_components']['second_odd_left']==old['six_untouched_components']['second_odd_left'],'current_supplier_actual_bank_exact_match')
ok(old['all_twenty_original_components']==src['error_components'] and len(src['error_components'])==20,'twenty_original_occurrences')
K=2**488
mu=F(1,6*int(inp['S'])**2); C2=F(old['C2_K']);C3=F(old['C3_K'])
a=F(int(inp['a_num']),int(inp['a_den'])); yc=F(int(inp['y_num']),int(inp['y_den']))
ok(a==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'both_physical_denominators')
D=mu*K*(K+1)/4+C2*(K-F(1,2))+abs(a)*C3/6
ok(D==F(old['Dhalf']),'exact_cubic_coefficient_reused')
T=(arb(-122985)/360).exp(); s=arb(1)/180; w=arb(1)/360
rho=w*ball(D)*T**3/(3*s).expm1()
oldradius=arb(src['error_components']['second_odd_left']).upper()
ok(0<rho<oldradius,'strict_complete_second_odd_tail_improvement')
# Complete geometric tail omits the endpoint k=0: new first j=-122987.
partial=sum((w*ball(D)*(T*(-k*s).exp())**3 for k in range(1,101)),arb(0))
remaining=rho*(-300*s).exp()
ok((partial+remaining).overlaps(rho) and 0<partial<rho,'complete_strict_grid_100plus_infinite_remainder')
external=old['retained_twelve_signed_occurrences']
five={k:v for k,v in old['six_untouched_components'].items() if k!='second_odd_left'}
ok(len(external)==12 and len(five)==5 and set(external)|set(five)|{'source','odd_left','second_odd_left'}==set(src['error_components']),'disjoint_full_twenty_partition')
centers=[arb(src['finite_grid'])]+[arb(v[0]) for v in external.values()]+[arb(old[k]) for k in ['LEFT224_head_retained','RIGHT96_head_retained','signed32_head_retained']]
center=sum(centers,arb(0))
complement=sum((arb(v[1]).upper() for v in external.values()),arb(0))+sum((arb(v).upper() for v in five.values()),arb(0))+arb(old['complete_composite_radius_retained']).upper()+arb(old['selected_complete_cubic_remainder']).upper()
source_old=center+arb(0,(complement+oldradius).upper())
source_new=center+arb(0,(complement+rho.upper()).upper())
ok(source_old.contains(source_new),'source_interval_nesting')
q,q0=int(chart['q']),int(chart['qprev'])
U0=F(*map(int,chart['r']))*q
ok(U0.denominator==1,'chart_integrality')
U0=int(U0); U1,rem=divmod(U0*q0+1,q)
D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
ok(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,'chart_exact_negative_orientation')
def x(v):
    v=F(v);return (P*v+R)/(D60*v+E)
x0=x(1); delta0=ball(x0-yc); Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
coord=arb(sm['original_window_coordinate'])
ok(Y.rad()<1 and -1<coord+Y*delta0<1,'same_window_reference')
scale=arb(10)**4037
ok(sm['smooth_floor_places']==4037,'full_smooth_floor')
smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
transport=abs(delta0)*(arb(31)/2-abs(delta0).log())
def level(z):return smooth-z+Y*delta0+arb(0,green)+arb(0,transport.upper())
oldlevel,newlevel=level(source_old),level(source_new)
for got,saved in zip([oldlevel.lower(),oldlevel.upper()],old['complete_parent_level_bounds'],strict=True):
    ok(abs(got-arb(saved))<arb('1e-470'),'prior_complete_level_reproduced')
ok(oldlevel.contains(newlevel) and newlevel<0,'physical_source_subtraction_nested')
m,M=Y-1-5/Y,Y+1+5/Y
ok(arb(1)/2-m<arb('1e-300').log(),'entire_left_transport_max_below_1e_minus300')
# Every supplier endpoint is taken before summation; no enclosing radius subtraction.
center_lo=sum((z.lower() for z in centers),arb(0))
base=ball(F(int(sm['smooth_floor'])+1,10**4037))-center_lo+(Y*delta0).upper()+green+transport.upper()+complement.upper()
anchors=[]
for v in map(F,['7/13','8/15','9/17','1/2']):
    y=x(v);dist=y-x0
    ok(dist==(1-v)/((D60*v+E)*(D60+E))>0,'literal_denominator_transport')
    d=ball(dist); wc=coord+Y*ball(y-yc)
    ok(0<d<arb(1)/2 and -1<wc<1,'same_window_anchor_modulus_domain')
    omega=d*(arb(3)/2-d.log())
    lo=newlevel.lower()+m*d-omega;hi=newlevel.upper()+M*d+omega
    uniform=hi+arb('1e-300')
    floor=base+(M*d).upper()+omega.upper()-rho.upper()
    if v==F(8,15):ok(uniform<0,'eight_fifteenths_complete_uniform_negative')
    if v==F(1,2):ok(lo<0<hi and floor>0,'one_half_not_certified_second_odd_only_stops')
    Harg=(1000*y+1)/(2001*y+2)
    ok(y.denominator==D60*v.numerator+E*v.denominator,'full_reduced_denominator')
    anchors.append({'v':str(v),'distance':enc(d),'window':enc(wc),'lower':enc(lo.lower()),'upper':enc(hi.upper()),'uniform_left_upper':enc(uniform.upper()),'second_odd_left_only_floor':enc(floor.lower()),'denominator_digits':[len(str(y.denominator)),len(str(Harg.denominator))]})
paths=['r739/cubic_tail.json','r739/cubic_tail.py','r659/refined_source.json','r696/refined_source.json','r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
out={'scope':'independently reconstructed conditional second_odd_left cubic cap; no new nodes','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},'new_node_count':0,'retained_existing_second_odd_nodes':575,'last_acquired_j':-122985,'first_strict_remaining_j':-122987,'effective_spacing':'1/180','weight':'1/360','K':str(K),'Dhalf':str(D),'new_second_odd_left_cap':enc(rho),'old_second_odd_left_cap':enc(oldradius),'complete_source_bounds':[enc(source_new.lower()),enc(source_new.upper())],'complete_parent_level_bounds':[enc(newlevel.lower()),enc(newlevel.upper())],'point_width_ratio':enc((newlevel.upper()-newlevel.lower())/(oldlevel.upper()-oldlevel.lower())),'anchor_rows':anchors,'all_twenty_occurrences_retained':True,'LEFT224_RIGHT96_odd32_preserved':True,'both_original_equations_required':True,'both_actual_roots_in_same_window_required':True,'universal_original_prefix_validity_verified':False,'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':dict(checks),'total_checks':sum(checks.values())}
(HERE/'second_odd_review.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ['new_second_odd_left_cap','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))
print('SOURCE_SHA256',sha(Path(__file__)))
print('RESULT_SHA256',sha(HERE/'second_odd_review.json'))
