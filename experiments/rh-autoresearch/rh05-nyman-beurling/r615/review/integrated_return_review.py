"""Independent finite rational controls for the moving-height return integral.

These controls check elementary finite identities and estimates; they do not
verify the Balazard--Martin improper-integral equation or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
C = Counter()


def ck(test, label):
    assert test, label
    C[label] += 1


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def frac(x):
    return x - floor(x)


def h(n):
    return sum((F(1, j) for j in range(1, n+1)), F(0))


def jcorr(x, v):
    return h(floor(v/x.denominator))/x.denominator


def primitive(q, s, n, j, x):
    d = q+s*x
    return -F(2, s*s)/d + (F(q, s*s)+F(2*j+1, 2*n*s))/d**2


def integrate_atom(q, s, n, a, b):
    if b <= a:
        return F(0)
    cuts = {a, b}
    for j in range(floor(n*a)+1, ceil(n*b)):
        cuts.add(F(j, n))
    cuts = sorted(cuts)
    val = F(0)
    for lo, hi in zip(cuts, cuts[1:]):
        j = floor(n*(lo+hi)/2)
        val += primitive(q,s,n,j,hi)-primitive(q,s,n,j,lo)
        # A midpoint check of the derivative using independent symbolic form.
        x = (lo+hi)/2
        d = q+s*x
        deriv = F(2,s)/d**2 - (F(2*q,s)+F(2*j+1,n))/d**3
        ck(deriv == (2*frac(n*x)-1)/(n*d**3), 'exact_cell_antiderivative')
    return val


def integrated_return(q,s,a,b,N):
    da,db = q+s*a,q+s*b
    delta=(b-a)/(da*db)
    M=floor(F(N,1)/da)
    total=F(0)
    atoms=[]
    for n in range(1,M+1):
        stop=min(b,(F(N,n)-q)/s)
        atom=integrate_atom(q,s,n,a,stop)
        ck(abs(atom)<=1/(4*n*n*da**3), 'centered_B2_each_atom_bound')
        atoms.append(atom)
        total+=atom
    for K in [1,2,3,7,ceil(1/(4*(b-a)))]:
        beta_mean=(1/da+1/db)/2
        rhs=beta_mean*h(K)+db/(4*(b-a)*da**2*K)
        ck(abs(total/delta)<=rhs, 'complete_moving_cutoff_split_bound')
        low=sum(atoms[:K],F(0))
        ck(abs(low/delta)<=beta_mean*h(K),'exact_low_frequency_mean_weight')
        high=sum(atoms[K:],F(0))
        ck(abs(high/delta)<=db/(4*(b-a)*da**2*K),'exact_high_frequency_bound')
    # Cutoff equality and rational rays need no integral point-mass correction.
    for n in range(1,M+1):
        cutoff=(F(N,n)-q)/s
        if a<=cutoff<=b:
            ck(n*(q+s*cutoff)==N,'exact_height_cutoff_boundary')
        for j in range(ceil(n*a),floor(n*b)+1):
            w=F(j,n)
            if w<a or w>b:
                continue
            ck((n<=F(N,1)/(q+s*w))==(q*n+s*j<=N),
               'rational_ray_same_global_height')
    return {'q':q,'q0':s,'a':str(a),'b':str(b),'N':N,'M':M,
            'integrated_terminal':str(total/delta)}


def rational_corrections():
    # Matrices have p*q0-p0*q=-1; w charts increase.
    for p,p0,q,s in [(1,1,2,1),(1,2,3,5),(2,1,5,2),(3,1,7,2)]:
        ck(p*s-p0*q==-1,'negative_unimodular_chart')
        for w in [F(1,7),F(1,4),F(2,7),F(1,3),F(3,8),F(2,5)]:
            beta=1/(q+s*w)
            x=F(p+p0*w,q+s*w)
            # Terminal w has numerator B and denominator A; beta=A/Q.
            for N in [1,2,5,13,31,83,201]:
                ck(beta*jcorr(w,N*beta)==jcorr(x,F(N)),
                   'even_prefix_exact_rational_J_cancellation')


def original_gap_geometry():
    from flint import arb, ctx
    ctx.prec=1536
    sys.set_int_max_str_digits(100000)
    root=Path(__file__).resolve().parents[2]
    inp_path=root/'r519/input.json'
    band_path=root/'r611/native_child.json'
    inp=json.loads(inp_path.read_text())
    band=json.loads(band_path.read_text())
    ck(hashlib.sha256(inp_path.read_bytes()).hexdigest()==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'fixed_original_input_hash')
    lo,hi=[F(*map(int,row)) for row in band['original_root_band']]
    last=band['centers'][-1]
    q,s=int(last['q']),int(last['qprev'])
    r=F(*map(int,last['r']))
    t=lambda x:(1/(q*(x-r))-s)/q
    u,v=t(hi),t(lo)
    a,b=1/v,1/u
    da,db=q+s*a,q+s*b
    ell=b-a
    K0=int(inp['chart_integer'])
    ck(K0<lo<hi<K0+1,'actual_original_band_integer_chart')
    ck(ell>0 and ell<F(1,7),'actual_containing_reciprocal_tail_width')
    ck(db/da<F(9,8),'actual_full_denominator_ratio')
    ck(da>5,'actual_full_denominator_above_five')
    ck((hi-lo)==ell/(da*db),'actual_original_physical_gap_formula')
    new=da*(K0-43326)
    ab=lambda x:arb(x.numerator)/x.denominator
    target=arb('3.426569599775682977e4086')
    ck(ab(new)>target,'new_claimed_gap_lower_bound')
    old=arb(band['complete_source_gap_barrier'][0])
    ck(ab(new)>old,'new_gap_improves_prior_recorded_bound')
    ck(ab(new)/old>arb('1.0997231916'),'new_gap_improvement_ratio')
    ck(2*ab(da).log()>3,'physical_denominator_log_offset_absorbs_three')
    ck(F(1,1000)+F(3,4002)-F(2,4000)>F(1,1000),
       'original_alpha_strict_lower_bound')
    ball=lambda x:x.str(90,more=True)
    return {'input_sha256':hashlib.sha256(inp_path.read_bytes()).hexdigest(),
            'band_sha256':hashlib.sha256(band_path.read_bytes()).hexdigest(),
            'precision_bits':1536,
            'reciprocal_tail_width':ball(ab(ell)),
            'dmin_over_q':ball(ab(da/q)),
            'dmax_over_dmin':ball(ab(db/da)),
            'new_gap_bound_dmin_times_chart_integer_minus_43326':ball(ab(new)),
            'old_recorded_gap_bound':ball(old),
            'improvement_ratio':ball(ab(new)/old),
            'conditional_on_both_original_roots_and_prior_reconstruction':True,
            'actual_pair_exclusion_claimed':False}


def combined_crossing_controls():
    cases=0
    zero_width=0
    right_equalities=0
    for p,p0,q,s in [(1,1,2,1),(1,2,3,5),(2,1,5,2),(3,1,7,2)]:
        for a,b in [(F(1,7),F(2,7)),(F(1,4),F(1,3)),
                    (F(1,3),F(5,12)),(F(1,5),F(1,4))]:
            d=lambda w:q+s*w
            X=lambda w:F(p+p0*w,d(w))
            y,z=X(a),X(b)
            delta=z-y
            L=lambda w:(2*X(w)-y-z)/delta
            g=lambda w:L(w)/d(w)
            gp=lambda w:-s*L(w)/d(w)**2+2/(delta*d(w)**3)
            # Force left and right cutoff/rational equalities as well as literal N.
            for N in sorted({ceil(1/(2*delta)),
                             q*a.denominator+s*a.numerator,
                             q*b.denominator+s*b.numerator,17}):
                Ma,Mb=floor(F(N,1)/d(a)),floor(F(N,1)/d(b))
                saw=lambda w,M:sum(((frac(m*w)-F(1,2))/m
                                   for m in range(1,M+1)),F(0))
                favg=saw(a,Ma)/d(a)+saw(b,Mb)/d(b)
                crossing=F(0)
                cuts={a,b}
                for m in range(1,Ma+1):
                    c=(F(N,m)-q)/s
                    if a<c<b:
                        cuts.add(c)
                    if c==a:
                        zero_width+=1
                    stop=min(m*b,(F(N)-q*m)/s)
                    for j in range(floor(m*a)+1,floor(stop)+1):
                        w=F(j,m)
                        ck(a<w<=b and q*m+s*j<=N,
                           'direct_combined_crossing_support')
                        crossing+=g(w)/m
                        if w==b and q*m+s*j==N:
                            right_equalities+=1
                    for j in range(floor(m*a)+1,ceil(m*b)):
                        cuts.add(F(j,m))
                integral=F(0)
                ordered=sorted(cuts)
                for lo,hi in zip(ordered,ordered[1:]):
                    mid=(lo+hi)/2
                    M=floor(F(N,1)/d(mid))
                    coeff=sum((F(2*floor(m*mid)+1,2*m)
                               for m in range(1,M+1)),F(0))
                    S=lambda w:M*w-coeff
                    ck(S(mid)==saw(mid,M),'combined_actual_saw_cell')
                    # Exact primitive of g'*S-{N beta}g on this one cell.
                    V=lambda w:S(w)*g(w)-N*delta*L(w)**2/4
                    lhs=gp(mid)*S(mid)-(F(N,1)/d(mid)-M)*g(mid)
                    deriv=M*g(mid)+S(mid)*gp(mid)-N*L(mid)/d(mid)**2
                    ck(lhs==deriv,'combined_cell_exact_derivative')
                    if s<=q and b-a<F(1,7):
                        ck(s*delta*d(mid)<=s*(b-a)/d(a)<1,
                           'combined_concavity_dimensionless_bound')
                        ck(gp(mid)>0,'combined_positive_probability_density')
                        gpp=-8*s/(delta*d(mid)**4)+2*s*s*L(mid)/d(mid)**3
                        ck(gpp<0,'combined_decreasing_probability_density')
                    integral+=V(hi)-V(lo)
                boundary=F(0)
                for m in range(Mb+1,Ma+1):
                    c=(F(N,m)-q)/s
                    Z=(F(N)-q*m)/s
                    ck(a<=c<b,'combined_cutoff_half_open_range')
                    ck(m*c==Z,'combined_cutoff_actual_phase')
                    boundary+=(frac(Z)-F(1,2))*L(c)/N
                ck(favg+crossing==integral-boundary,
                   'exact_complete_endpoint_plus_crossing_return')
                ck(L(a)==-1 and L(b)==1,'combined_original_chord_endpoint_signs')
                ck(delta*(L(b)**2-L(a)**2)/4==0,
                   'combined_cancelled_N_beta_g_integral')
                ck(g(b)-g(a)==1/d(a)+1/d(b),
                   'combined_exact_probability_normalization')
                ck(Ma-Mb<=N*s*delta+1,'combined_boundary_row_count')
                if N==ceil(1/(2*delta)) and s<=q and b-a<F(1,7):
                    budget=(b-a)/q+F(s,2)*delta+F(1,2*N)
                    ck(budget<F(1,q),'combined_original_cutoff_boundary_bound')
                cases+=1
    ck(zero_width>0,'combined_zero_width_left_rows_exercised')
    ck(right_equalities>0,'combined_right_boundary_height_equalities_exercised')
    return {'cases':cases,'zero_width_left_rows':zero_width,
            'right_boundary_height_equalities':right_equalities,
            'psi_at_integers':'-1/2',
            'stronger_resonance_bound_claimed':False}


def main():
    rational_corrections()
    rows=[]
    for q,s in [(1,1),(2,1),(3,2),(5,3),(8,5)]:
        for a,b in [(F(1,7),F(2,7)),(F(1,4),F(1,3)),
                    (F(1,3),F(5,12)),(F(7,20),F(9,25)),
                    (F(1,5),F(1,5)+F(1,37))]:
            delta=(b-a)/((q+s*a)*(q+s*b))
            for N in [1,7,ceil(1/(2*delta)),ceil(1/(2*delta))+3]:
                rows.append(integrated_return(q,s,a,b,N))
    geometry=original_gap_geometry()
    combined=combined_crossing_controls()
    result={'scope':'independent exact finite arithmetic; not Lean or improper integral proof',
            'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'assertions':dict(C),'total_assertions':sum(C.values()),
            'cases':len(rows),'sample_cases':rows[:8],
            'original_gap_geometry':geometry,
            'combined_endpoint_crossing_identity':combined,
            'original_pair_exclusion_claimed':False}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'cases':len(rows),'total_assertions':sum(C.values())}))


if __name__=='__main__':
    main()
