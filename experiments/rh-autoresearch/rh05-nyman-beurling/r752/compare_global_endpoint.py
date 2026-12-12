"""Compare sealed independent endpoints and supplement two original chart anchors."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=60000
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def rd(p):return json.loads((HERE/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def aa(v):
    v=Q(v);return arb(v.numerator)/v.denominator
def st(v,n=220):return v.str(n,more=True)
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
a,b=rd('global_endpoint.json'),rd('review/original_prefix_review.json')
ck(sha(HERE/'review/original_prefix_review.py')==
   '17c3dfcf063addce3376b425d4c9b1a844474eca9d71db40c1fa6f3a8fbea36f',
   'sealed_independent_program')
ck(sha(HERE/'review/original_prefix_review.json')==
   '5572d6c72e888604eb36ef9b32628e6c89f88b2d982fefebee423d24fe394f6c',
   'sealed_independent_result')
for doc,p in [(a,'global_endpoint.py'),(b,'review/original_prefix_review.py')]:
    ck(sha(HERE/p)==doc['program_sha256'],'actual_program_identity')
    for q,h in doc['dependency_sha256'].items():
        ck(sha(ROOT/q)==h,'actual_mathematical_inputs')
t=b['original_global_tail'];end=t['exact_original_prefixes']['K']
ck(Q(a['original_X_K'])==Q(end['X']) and Q(a['original_Z_K'])==Q(end['Z']),
   'independent_exact_original_huge_endpoints')
ck(Q(a['signed_center_exact'])==Q(t['center_exact']),'independent_exact_signed_center')
for key,other in [('prefix_C2B',t['local_budget']['C2']),('prefix_C3B',t['local_budget']['C3']),
                  ('global_g2',t['global_budget']['C2']),('global_g3',t['global_budget']['C3'])]:
    ck(Q(a[key])==Q(other),'same_original_budget_values')
for x,y in [('safe_complete_radius','safe_radius'),('telescoped_complete_radius','tight_radius'),
            ('signed_center','center')]:
    ck(arb(a[x]).overlaps(arb(t[y])),'same_complete_global_tail_enclosure')
ck(a['all_twenty_original_components']==b['all_twenty_original_components'],
   'same_all_twenty_original_occurrences')
variant=b['physical_variants']['tight_telescoping']
alo,ahi=map(arb,a['complete_parent_level_bounds'])
blo,bhi=map(arb,variant['complete_reference_F_bounds'])
ck(alo<blo<bhi<ahi<0,'independent_direct_physical_endpoints_inside_primary_ball')
gap=max(abs(alo-blo).upper(),abs(ahi-bhi).upper())
ck(gap<arb('1.5e-305'),'complete_endpoint_rounding_allowance')
arows={x['v']:x for x in a['anchor_rows']};brows={x['v']:x for x in variant['anchor_rows']}
common=sorted(set(arows)&set(brows),key=Q)
for v in common:
    x,y=arows[v],brows[v]
    ck(x['physical_denominator']==y['physical_denominator'] and
       x['Hphys_denominator']==y['Hphys_denominator'],'same_full_original_denominators')
    ck(arb(x['window_coordinate']).overlaps(arb(y['window_coordinate'])),
       'same_original_window_coordinate')
    for key in ['uniform_right_lower','uniform_left_upper']:
        ck(abs(arb(x[key])-arb(y[key]))<arb('1.5e-305'),'same_complete_exterior_bounds')
for doc in [a,b['original_contract']]:
    ck(not doc['Lean_acceptance_claimed'] and not doc['original_pair_excluded']
       and not doc['shift61_used'] and doc['literal_N']=='ceil(1/(2Delta))',
       'same_unclosed_original_contract')
# Supplementary anchors evaluated from sealed independent endpoints, after sealing.
inp=json.loads((ROOT/'r519/input.json').read_text())
sm=json.loads((ROOT/'r519/smooth.json').read_text())
phy=json.loads((ROOT/'r558/joint_supplier.json').read_text())
yc=Q(int(inp['y_num']),int(inp['y_den']))
chart=b['full_original_chart'];P,R,D,E=(int(chart[k])for k in ['P','R','DD','E'])
ck(P*E-R*D==-1 and min(D,E)>0,'supplementary_original_chart')
Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
sc=arb(sm['original_window_coordinate']);m,M=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300')
def x(v):return (P*v+R)/(D*v+E)
supp=[]
for v in map(Q,['127/250','45/88','23/45']):
    point=x(v);dq=point-x(Q(1));ds=aa(dq);wc=sc+Y*aa(point-yc)
    ck(dq==(1-v)/((D*v+E)*(D+E))>0 and -1<wc<1,
       'supplementary_anchor_same_original_W')
    omega=ds*(arb(3)/2-ds.log())
    for name in ['safe','tight_telescoping']:
        lo,hi=map(arb,b['physical_variants'][name]['complete_reference_F_bounds'])
        lower,upper=lo+m*ds-omega-eps,hi+M*ds+omega+eps
        if v==Q(127,250):ck(lower>arb('1.39612e-300'),'stronger_positive_exterior_independent')
        if v==Q(45,88):ck(upper<arb('-1.98678e-298'),'stronger_negative_exterior_independent')
        if v==Q(23,45):ck(upper>0,'next_requested_upper_certificate_not_yet_closed')
        supp.append({'v':str(v),'radius_variant':name,
                     'uniform_right_lower':st(lower.lower()),'uniform_left_upper':st(upper.upper()),
                     'physical_denominator':str(point.denominator),
                     'Hphys_denominator':str(((1000*point+1)/(2001*point+2)).denominator)})
ck(Q(45,88)-Q(127,250)==Q(37,11000),'exact_stronger_conditional_width')
out={'scope':'sealed independent comparison and explicitly subsequent supplementary anchors',
     'program_sha256':sha(Path(__file__)),'primary_program_sha256':sha(HERE/'global_endpoint.py'),
     'primary_result_sha256':sha(HERE/'global_endpoint.json'),
     'sealed_review_program_sha256':sha(HERE/'review/original_prefix_review.py'),
     'sealed_review_result_sha256':sha(HERE/'review/original_prefix_review.json'),
     'common_anchor_count':len(common),'common_anchors':common,'maximum_physical_endpoint_difference':st(gap),
     'subsequent_supplementary_anchors':supp,'stronger_conditional_band':['127/250','45/88'],
     'stronger_conditional_width':'37/11000','original_pair_excluded':False,
     'Lean_acceptance_claimed':False,'verified_milestone_delta':0,
     'checks':dict(C),'total_checks':sum(C.values())}
(HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print('CHECKS',out['total_checks'],'COMMON_ANCHORS',len(common),'ENDPOINT_DIFFERENCE',st(gap,30))
for row in supp:print(row['v'],row['radius_variant'],arb(row['uniform_right_lower']).str(24),arb(row['uniform_left_upper']).str(24))
