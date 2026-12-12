"""Original cubic increment moments and a quadratic box dual on the same cut.

Only the two children of (3K,4K] receive a new certificate. All other blocks,
the complete continuation and native prerequisites remain in their existing
sources. Python3.12 and python-flint; no Lean or arithmetic-orbit attainment.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNTS=Counter()

def ck(ok,label):
    assert ok,label
    COUNTS[label]+=1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name,path):
    spec=spec_from_file_location(name,ROOT/path)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

five=load('degree5','r774/degree_five_moments.py')
opt=load('two_moment','r765/two_moment_envelope.py')
native=load('original_native','r770/subdivide_7k2.py')
aa,outward=native.aa,native.outward

def square_sum(n): return Q(n*(n-1)*(2*n-1),6)

def tau(s,nodes):
    vals=[Q(1,s+i) for i in nodes]
    val=sum(vals,Q(0))
    for x in vals: val*=x
    return val

def gamma(a,p,q,B): return tau(a+1,(p,q,B))-tau(a+2,(p,q,B))

def profile(a,r,t,z):
    val,rec,_=opt.minimize(a,r,t,z)
    if rec is None:
        u=Q(0) if t==0 else square_sum(r) if t==r else Q(0)
        return val,None,u
    p,m,alpha,beta=rec;q=p+m+1
    u=square_sum(q)-square_sum(p+1)+alpha*p*p+beta*q*q
    return val,rec,u

def second_prefix(a,b,Xa,Xb,Vdiff,Wdiff,Rdiff):
    return (b*(b+1)*(2*b+1)*Xb-a*(a+1)*(2*a+1)*Xa-2*Rdiff+3*Wdiff-Vdiff)/6

def finite_controls():
    for n,m,a,b in product(range(7),range(1,7),range(-2,8),range(-2,4)):
        M,_=five.floor_moments(n,a,b,m)
        for p in range(6):
            for q in range(6-p):
                ck(M[p,q]==sum(k**p*((a*k+b)//m)**q for k in range(n)),
                   'all_twenty_one_degree_five_floor_moments_direct')
    for S in range(2,11):
      for A in range(1,S):
       for N in (0,1,S-1,S,S+2,2*S+1):
        got=five.moments(A,S,N)
        X=[Q(0)];V=[Q(0)];W=[Q(0)];R=[Q(0)];Z=Q(0)
        for n in range(1,N+1):
            f=Q(n*A%S,S);u=f*f-f+Q(1,6)-Q(1,6*S*S)
            X.append(X[-1]+u);V.append(V[-1]+n*u)
            W.append(W[-1]+n*n*u);R.append(R[-1]+n**3*u)
            Z+=f**3-Q(3,2)*f*f+f/2
        ck(tuple(got[:5])==(X[-1],Z,V[-1],W[-1],R[-1]),'five_original_observations_direct')
        for a in range(min(5,N)):
            rhs=second_prefix(a,N,X[a],X[N],V[N]-V[a],W[N]-W[a],R[N]-R[a])
            ck(rhs==sum((n*n*X[n] for n in range(a+1,N+1)),Q(0)),
               'unreset_original_second_prefix_moment_with_all_differences')
    modes=set();strict=0;repeated=0
    for a in (Q(0),Q(1,3)):
      for r in range(1,7):
       for y in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(y,Q(0));z=sum((i*y[i] for i in range(r)),Q(0));u=sum((i*i*y[i] for i in range(r)),Q(0))
        value,rec,ustar=profile(a,r,t,z)
        if rec is None:
            modes.add('empty' if t==0 else 'full' if t==r else 'singleton')
            ck(u==ustar,'degenerate_second_moment_is_fixed');continue
        p,m,alpha,beta=rec;q=p+m+1;B=r-1
        modes.add('chord');repeated+=q==B
        h=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
        gam=gamma(a,p,q,B)
        ck(gam>0 and u>=ustar,'positive_quadratic_multiplier_and_minimal_second_moment')
        strict+=u>ustar
        if q<B:
            ck(gam==(opt.weight(a,B)-opt.weight(a,p)-(B-p)*h)/((B-p)*(B-q)),
               'gamma_equals_distinct_node_chord_residual_ratio')
        else:
            deriv=-2/Q(a+1+B)**3+2/Q(a+2+B)**3
            ck(gam==(deriv-h)/(B-p),'repeated_right_node_Hermite_multiplier')
        for i in range(r):
            ys=alpha if i==p else beta if i==q else Q(p<i<q)
            res=opt.weight(a,i)-opt.weight(a,p)-(i-p)*h-gam*(i-p)*(i-q)
            fact=-(i-p)*(i-q)*(i-B)*(tau(a+1,(p,q,B,i))-tau(a+2,(p,q,B,i)))
            ck(res==fact,'all_site_exact_rational_interpolation_identity')
            ck(res*(y[i]-ys)>=0,'all_site_box_dual_support_with_fractional_boundaries')
        obj=sum((opt.weight(a,i)*y[i] for i in range(r)),Q(0))
        ck(obj>=value+gam*(u-ustar),'quadratic_dual_valid_on_actual_three_moment_fiber')
    ck(modes=={'empty','full','singleton','chord'} and repeated>0 and strict>0,
       'all_degeneracies_repeated_node_and_strict_gain_exercised')
    return {'modes':sorted(modes),'repeated_node_cases':repeated,'strict_variance_cases':strict}

def main():
    finite=finite_controls();ctx.prec=60000
    old=json.loads((ROOT/'r770/subdivide_7k2.json').read_text())
    inp=json.loads((ROOT/'r519/input.json').read_text())
    for p,h in old['dependency_sha256'].items(): ck(sha(ROOT/p)==h,'inherited_dependency_hash')
    A,S=int(inp['A']),int(inp['S']);K=2**496;C=Q(old['local_budget']['C2'])
    vals={};depths={}
    for label,Ns in zip(old['labels'],old['cutoffs']):
        N=int(Ns);X,Z,V,W,R,depth=five.moments(A,S,N)
        depths[label]=depth
        for name,x in zip(('X','Z','V','W'),(X,Z,V,W)):
            ck(x==Q(old['moments_exact'][name+'_'+label]),'all_seventy_two_inherited_observations_reacquired')
        vals[label]=R
        for off in (-1,1):
            adj=five.moments(A,S,N+off)
            n=N+1 if off==1 else N;f=Q(n*A%S,S)
            u=f*f-f+Q(1,6)-Q(1,6*S*S)
            ck(adj[4]-R==off*n**3*u,'huge_original_cubic_moment_bidirectional_single_increment')
    rows=[];gainlo=gainhi=Q(0);seconds={}
    for block in old['blocks']:
        al,bl=block['labels'];a,b=int(block['a']),int(block['b']);r=b-a
        v=lambda n,l:Q(old['moments_exact'][n+'_'+l])
        U=second_prefix(a,b,v('X',al),v('X',bl),v('V',bl)-v('V',al),v('W',bl)-v('W',al),vals[bl]-vals[al])
        seconds[al+bl]=U
        sm,fst=Q(block['sum_exact']),Q(block['first_moment_exact'])
        position2=U-2*(a+1)*fst+(a+1)**2*sm
        actual_u=(square_sum(r)+position2/C)/2
        t,z=Q(block['t']),Q(block['z'])
        both=[]
        for comp in (False,True):
            tt,zz,uu=(r-t,Q(r*(r-1),2)-z,square_sum(r)-actual_u) if comp else (t,z,actual_u)
            value,rec,us=profile(a,r,tt,zz)
            ck(rec is not None and uu>us,'every_original_second_moment_strictly_excludes_old_profile')
            if 'Scut' not in block['labels']:continue
            p,m,alpha,beta=rec;q=p+m+1;B=r-1
            gam=gamma(a,p,q,B);gain=2*C*gam*(uu-us)
            ck(p<q<B and gam>0 and gain>0,'same_two_children_have_positive_strict_certificates')
            h=(opt.weight(a,q)-opt.weight(a,p))/(q-p)
            ck(gam==(opt.weight(a,B)-opt.weight(a,p)-(B-p)*h)/((B-p)*(B-q)),
               'huge_gamma_exact_chord_ratio')
            both.append({'complement':comp,'p':str(p),'q':str(q),'alpha':str(alpha),'beta':str(beta),
                         'actual_second':str(uu),'old_second':str(us),'gamma':str(gam),'gain_exact':str(gain),
                         'gain':outward(aa(gain))})
            if comp:gainhi+=gain
            else:gainlo+=gain
        if both:
            rows.append({'labels':block['labels'],'a':str(a),'b':str(b),'second_prefix_exact':str(U),'certificates':both})
    ck(len(vals)==18 and len(rows)==2 and len(seconds)==17,'same_eighteen_cutoffs_and_only_same_two_children_changed')
    pc,pr=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    low,high=pc-pr+gainlo,pc+pr-gainhi
    center,radius=(low+high)/2,(high-low)/2
    ck(pc-pr<low<0<high<pc+pr,'complete_interval_strictly_nests_and_contains_zero')
    ck(pr-radius==(gainlo+gainhi)/2 and center-pc==(gainlo-gainhi)/2,'exact_signed_radius_and_center_updates')
    # F=other-R: physical lower receives source UPPER gain, and conversely.
    level=[arb(old['complete_parent_level_bounds'][0]).lower()+aa(gainhi).lower(),
           arb(old['complete_parent_level_bounds'][1]).upper()-aa(gainlo).lower()]
    ck(level[0]<level[1],'physical_level_order_with_correct_endpoint_swap')
    phy=json.loads((ROOT/'r558/joint_supplier.json').read_text())
    sm=json.loads((ROOT/'r519/smooth.json').read_text())
    cc=json.loads((ROOT/'r611/native_child.json').read_text())['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'chart_numerator_integral');U0=int(U0)
    U1,remainder=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(remainder==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and min(D,E)>0,
       'original_chart_full_denominators_and_orientation')
    x=lambda v:(P*v+R0)/(D*v+E)
    x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    wc=arb(sm['original_window_coordinate']);mlo,mhi=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300')
    anchors=[]
    for s in ('509461/1000000','509695/1000000','509462/1000000','509694/1000000'):
        v=Q(s);pt=x(v);delta=pt-x0;ds=aa(delta)
        ck(delta==(1-v)/((D*v+E)*(D+E))>0 and -1<wc+Y*aa(pt-yc)<1,
           'same_window_anchor_with_complete_displacement')
        omega=ds*(arb(3)/2-ds.log())
        ll=level[0]+mlo*ds-omega-eps;hh=level[1]+mhi*ds+omega+eps
        anchors.append({'v':s,'lower':outward(ll.lower()),'upper':outward(hh.upper())})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[1]['upper'])<0,'previous_root_band_preserved_conditionally')
    # A separate safe, linear update of the twenty-component signed source.
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    heads[hs]=outward(arb(heads[hs])+aa(center-pc))
    radii[rs]=outward((arb(radii[rs])-aa(pr-radius)).upper())
    ck(len(heads)==len(radii)==20 and all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs)
       and all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs),
       'all_twenty_occurrences_and_nineteen_other_slots_literal')
    deps=['r774/degree_five_moments.py','r770/subdivide_7k2.json','r519/input.json','r519/smooth.json',
          'r558/joint_supplier.json','r611/native_child.json','r765/two_moment_envelope.py','r770/subdivide_7k2.py']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
            'shared_dev_read_input':'9cefd19ed60c59d6bd0a4831acdfc702c167234b','finite_controls':finite,
            'R_exact':{k:str(v) for k,v in vals.items()},'Euclidean_depths':depths,
            'second_prefix_moments_exact':{k:str(v) for k,v in seconds.items()},'rows':rows,
            'new_source_lower_gain_exact':str(gainlo),'new_source_upper_gain_exact':str(gainhi),
            'new_source_lower_gain':outward(aa(gainlo)),'new_source_upper_gain':outward(aa(gainhi)),
            'center_exact':str(center),'radius_exact':str(radius),'center':outward(aa(center)),
            'radius':outward(aa(radius)),'radius_saving_percent':outward(aa(100*(pr-radius)/pr)),
            'remaining_radius_exact':old['remaining_radius_exact'],'all_retained_centers':heads,'all_retained_radii':radii,
            'complete_physical_level_bounds':list(map(outward,level)),'anchor_rows':anchors,
            'conditional_target_band':['509462/1000000','509694/1000000'] if arb(anchors[2]['lower'])>0 and arb(anchors[3]['upper'])<0 else old['conditional_target_band'],
            'new_cutoffs':0,'new_log_grid_nodes':0,'new_original_cubic_observations':18,'changed_blocks':2,
            'retained_obligations_source':'r770/subdivide_7k2.json','literal_N':old['literal_N'],
            'universal_prefix_validity_verified':False,'physical_realization_verified':False,
            'actual_root_existence_and_window_membership_verified':False,'original_pair_excluded':False,
            'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'shift61_used':False,
            'checks':dict(COUNTS),'total_checks':sum(COUNTS.values())}
    (HERE/'quadratic_support.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'DEPTHS',depths)
    for k in ('new_source_lower_gain','new_source_upper_gain','center','radius','radius_saving_percent','conditional_target_band'):
        print(k,result[k])
    for row in anchors:print('ANCHOR',row['v'],arb(row['lower']).str(30),arb(row['upper']).str(30))

if __name__=='__main__':main()
