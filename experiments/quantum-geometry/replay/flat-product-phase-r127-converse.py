#!/usr/bin/env python3
"""Check the exact ternary comparison at the 279-query converse frontier."""

import hashlib
import json
import math
import sys
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B = F(14, 125), F(6, 125)
S = F(131, 2_500_000)
Q = 2**48
THRESHOLD = F(1, 20)
ETA = F(1, 10**8)
OLD_PRE = F(327244627, 6250000000000)
MIX = F(1, 10**10)
MIX_ALLOWANCE = F(2, 10**18)
MARGIN = F(1, 10**17)
T = F(1,20) + MIX_ALLOWANCE + MARGIN
LOWER, UPPER = '52.36909833525', '52.36909833526'
PPM = 10**6


def sha(data):
    return hashlib.sha256(data).hexdigest()


def source(radius, donor):
    return ((donor-S,B+S,1-donor-B), (donor-radius,B+radius,1-donor-B))

def check_decoder(p, q, radius, donor):
    target = tuple(pj+radius/S*(qj-pj) for pj,qj in zip(p,q))
    sp, sr = source(radius,donor)
    shifts = tuple(qj-pj for pj,qj in zip(p,q))
    neg = tuple(max(-x/S,0) for x in shifts)
    pos = tuple(max(x/S,0) for x in shifts)
    neutral = tuple((uj - sr[0]*nj - sr[1]*pj)/sr[2]
                    for uj,nj,pj in zip(target,neg,pos))
    transport = sum(pos)
    assert transport == sum(neg) <= 1
    # Unused parts of both active symbols use the same neutral decoder.
    common = tuple(x/(1+(1-transport)*(sr[0]+sr[1])/sr[2]) for x in neutral)
    decoder = (tuple(n + (1-transport)*c for n,c in zip(neg,common)),
               tuple(p + (1-transport)*c for p,c in zip(pos,common)),
               common)
    assert all(min(row) >= 0 and sum(row)==1 for row in decoder)
    assert tuple(sum(sp[k]*decoder[k][j] for k in range(3)) for j in range(len(p))) == q
    assert tuple(sum(sr[k]*decoder[k][j] for k in range(3)) for j in range(len(p))) == target
    return target

def grouped_row_audit(radius, eta):
    singleton = (A,B,1-A-B)
    shared = (A,B,A,B,1-2*(A+B))
    a,b = A-S/2,B+S/2
    d = F(int(Q*S/(2*A-S)),Q)
    routings = [(a*(1+e),b*(1+e),a*(1-e),b*(1-e),shared[-1]) for e in (-d,d)]
    full = [(A-S,B+S,A,B,shared[-1]),(A,B,A-S,B+S,shared[-1])]
    prefix = [(singleton,(A-S,B+S,singleton[-1])),((F(1),),(F(1),))]
    prefix += [(shared,q) for q in routings+full]
    terminal = [((F(1),),(F(1),))]
    for p in (singleton,shared):
        for i,j in permutations(range(len(p)),2):
            terminal.append((p,tuple(x+S*(int(k==j)-int(k==i)) for k,x in enumerate(p))))
    for p,q in prefix:
        check_decoder(p,q,radius,A)
    for p,q in terminal:
        check_decoder(p,q,radius,B)
    if not eta:
        return {'prefix_decoder_rows':len(prefix),'terminal_decoder_vertices':len(terminal)}
    first = [check_decoder(p,q,radius-eta,A) for p,q in prefix]
    kappa = eta/(2*(A+B))
    witnesses = []
    for u in first[2:]:
        reported = tuple(x*(1-kappa) for x in u[:-1]) + (u[-1]+eta,)
        assert min(reported) > 0 and sum(reported) == 1
        assert sum(abs(x-y) for x,y in zip(reported,u))/2 == eta
        tv = sum(abs(x-y) for x,y in zip(reported,shared))/2
        assert tv <= radius and reported[-1]-shared[-1] == eta
        witnesses.append({'oriented_reported_row':list(map(str,reported)),'tv':str(tv)})
    return {'prefix_decoder_rows':len(prefix),'terminal_decoder_vertices':len(terminal),
            'first_decoder_rows':len(first),'replacement_probability_given_active':str(kappa),
            'neutral_total':str(shared[-1]+eta),'old_neutral_total':str(shared[-1]),
            'each_new_neutral_fine_mass':str((shared[-1]+eta)/17),'rows':witnesses}

def outcomes(row, shots):
    for i in range(shots+1):
        for j in range(shots+1-i):
            yield i,j,math.comb(shots,i)*math.comb(shots-i,j)*row[0]**i*row[1]**j*row[2]**(shots-i-j)

def enclosure(x, digits=25):
    scale = 10**digits
    v = x*scale
    lo = v.numerator//v.denominator
    hi = -((-v.numerator)//v.denominator)
    return [lo,hi,scale]

def power_table(x,n):
    return tuple(pow(x,k) for k in range(n+1))

def evaluate(ppm, eta, t, lower, want_pass):
    radius = F(ppm)/10**6
    assert 0 < radius-eta <= radius < S < B
    n = 276 if eta else 277
    p_pre,r_pre=source(radius,A)
    p_end,r_end=source(radius,B)
    p_first,r_first=source(radius-eta,A) if eta else ((F(0),F(0),F(1)),)*2
    den = math.lcm(*(x.denominator for row in (p_pre,r_pre,p_end,r_end,p_first,r_first) for x in row))
    def weighted(row, steps):
        return list(outcomes(tuple(int(a*den) for a in row), steps))
    pre_p = tuple(int(x*den) for x in p_pre)
    pre_r = tuple(int(x*den) for x in r_pre)
    first_p,first_r = (weighted(p_first,int(bool(eta))),weighted(r_first,int(bool(eta))))
    end_p,end_r = weighted(p_end,2),weighted(r_end,2)
    special = []
    for ((a,b,fp),(_,_,fr)), ((c,d,ep),(_,_,er)) in product(zip(first_p,first_r),zip(end_p,end_r)):
        fp,fr = fp*ep,fr*er
        assert fp > 0 and fr > 0
        special.append((fp,fr,(a,b,c,d)))
    denom = den**279
    h = (p_pre[0]/r_pre[0])**27 * (p_pre[1]/r_pre[1])**19
    # The first and terminal counts are all zero at this threshold.
    # Their neutral likelihood ratios equal one.
    neg, pos = (p_pre[k]/r_pre[k] for k in (0,1))
    assert neg < 1 < pos
    neg_n,neg_d = power_table(neg.numerator,n),power_table(neg.denominator,n)
    pos_n,pos_d = power_table(pos.numerator,n),power_table(pos.denominator,n)

    def boundary(lo, hi, lhs, rhs, inclusive):
        # Find first j with positive excess, or nonnegative when inclusive.
        while lo<hi:
            mid=(lo+hi)//2
            a, b = lhs*pos_n[mid], rhs*pos_d[mid]
            if a>b or (inclusive and a==b):
                hi=mid
            else:
                lo=mid+1
        return lo

    weights_p,weights_r=tuple(power_table(w,n) for w in pre_p),tuple(power_table(w,n) for w in pre_r)
    sum_p=sum_r=ties=positive_count=tie_count=0
    for i in range(n+1):
        starts={}
        for sp,sr,_ in special:
            left,right=sp*h.denominator*neg_n[i],sr*h.numerator*neg_d[i]
            first_ge=boundary(0,n-i+1,left,right,True)
            if first_ge > n-i:
                continue
            at_tie = left*pos_n[first_ge] == right*pos_d[first_ge]
            if at_tie:
                j=first_ge
                mult=math.comb(n,i)*math.comb(n-i,j)
                ties += sr*mult*weights_r[0][i]*weights_r[1][j]*weights_r[2][n-i-j]
                tie_count += 1
            j=first_ge+int(at_tie)
            if j <= n-i:
                po,ro=starts.get(j,(0,0))
                starts[j]=(po+sp,ro+sr)
                positive_count+=n-i-j+1
        acc_p=acc_r=0
        choose_i = math.comb(n,i)
        for j in range(min(starts,default=n-i+1),n-i+1):
            po,ro=starts.get(j,(0,0))
            acc_p+=po
            acc_r+=ro
            common=choose_i*math.comb(n-i,j)
            k=n-i-j
            sum_p+=common*acc_p*weights_p[0][i]*weights_p[1][j]*weights_p[2][k]
            sum_r+=common*acc_r*weights_r[0][i]*weights_r[1][j]*weights_r[2][k]
    r_gt, r_eq, p_gt = F(sum_r,denom), F(ties,denom), F(sum_p,denom)
    assert r_gt<t<r_gt+r_eq, (ppm, enclosure(r_gt), enclosure(r_eq))
    max_reference_probability = p_gt+h*(t-r_gt)
    gap=lower-max_reference_probability
    assert (gap>0) == want_pass and gap != 0, (ppm, enclosure(gap))
    integer_digest=lambda x: sha(str(x).encode('ascii'))
    return {'ppm':ppm,'raw_radius':str(radius),'first_pre_report_radius':str(radius-eta),
            'neutral_reallocation':str(eta),'target_risk_test_mass':str(t),
            'ordinary_prefix_count':n,'first_distinguished_count':int(bool(eta)),'terminal_count':2,
            'threshold_counts':{'ordinary_minus':27,'ordinary_plus':19,'first_minus':0,'first_plus':0,'terminal_minus':0,'terminal_plus':0},
            'likelihood_threshold':str(h),
            'integer_masses':{'one_step_denominator':den,'path_denominator_power':279,
                'reference_strict_tail_numerator':str(sum_p),
                'target_strict_tail_numerator':str(sum_r),'target_tie_numerator':str(ties)},
            'summation_counts':{'all_atoms':(n+1)*(n+2)//2*len(special),'strict_tail_atoms':positive_count,'tie_atoms':tie_count},
            'target_strict_tail_dyadic_free_bounds':enclosure(r_gt),
            'target_tie_probability_bounds':enclosure(r_eq),
            'reference_roc_at_target_test_mass_bounds':enclosure(max_reference_probability),
            'lower_reference_minus_roc_bounds':enclosure(gap),
            'lower_reference_minus_roc_numerator_sign':(1 if gap>0 else -1),
            'lower_reference_minus_roc_reduced_numerator_sha256':integer_digest(gap.numerator),
            'lower_reference_minus_roc_reduced_denominator_sha256':integer_digest(gap.denominator),
            'certificate_passes':want_pass,
            'row_audit':grouped_row_audit(radius,eta)}

def rows_at(radius, audited_rows, nominal, kappa, mix=MIX):
    output = []
    for changed, tv in audited_rows:
        assert sum(abs(a-b) for a,b in zip(changed,nominal))/2 == tv
        pre = tuple(p/(1-kappa) for p in changed[:-1]) + (nominal[-1],)
        standard = tuple(q+radius/OLD_PRE*(p-q) for p,q in zip(pre,nominal))
        mixed = tuple((1-mix)*a+mix*b for a,b in zip(standard,changed))
        assert all(min(row)>0 and sum(row)==1 for row in (pre,standard,mixed))
        assert mixed[-1] == nominal[-1] + mix*ETA
        mixed_tv = sum(abs(a-b) for a,b in zip(mixed,nominal))/2
        assert mixed_tv <= (1-mix)*radius+mix*tv <= radius
        output.append({'row':list(map(str,mixed)), 'tv':str(mixed_tv)})
    return {'ppm':str(radius*PPM), 'maximum_mixture_rows':output}

def audit_grid_pair(before, at, margin, mix, before_test_mass, lower,
                    audited_rows, nominal, kappa):
    radius = F(at)/PPM
    assert F(at)-F(before) == F(1, 10**15)
    assert 0 < mix <= MIX and radius > OLD_PRE
    charge = mix*(radius-OLD_PRE+ETA)
    return dict(
        exact_threshold_ppm=at,
        exact_threshold_raw_radius=str(radius),
        converse_risk_strictly_above=str(THRESHOLD+margin),
        root_mixture_lambda=str(mix),
        exact_joint_mix_coupling_bound=str(charge),
        mixed_neutral_mass=str(nominal[-1]+mix*ETA),
        mixed_neutral_mass_each_label=str((nominal[-1]+mix*ETA)/17),
        root_rows=rows_at(radius, audited_rows, nominal, kappa, mix),
        exact_comparisons=[
            evaluate(before, F(0), before_test_mass, lower, False),
            evaluate(at, F(0), THRESHOLD+margin+charge, lower, True),
        ],
    )


def audit_subrow(lower):
    old_radius = OLD_PRE + ETA
    old_audit = grouped_row_audit(old_radius, ETA)
    nominal = (A, B, A, B, 1 - 2*(A+B))
    kappa = F(old_audit["replacement_probability_given_active"])
    assert kappa * (1 - nominal[-1]) == ETA
    audited_rows = [
        (tuple(map(F, row["oriented_reported_row"])), F(row["tv"]))
        for row in old_audit["rows"]
    ]
    lower_radius, upper_radius = F(LOWER)/PPM, F(UPPER)/PPM
    max_old_tv = max(tv for _, tv in audited_rows)
    assert max_old_tv == F(10473527736755373, 2*10**20)
    assert max_old_tv < lower_radius < upper_radius < F("52.36909834")/PPM
    assert OLD_PRE < lower_radius
    assert MIX*(upper_radius-OLD_PRE+ETA) < MIX_ALLOWANCE
    comparisons = [
        evaluate(LOWER, F(0), THRESHOLD, lower, False),
        evaluate(LOWER, F(0), T, lower, False),
        evaluate(UPPER, F(0), T, lower, True),
    ]
    fine_at = "52.369098335255740"
    original_margin_before, original_margin_at = "52.369098335256971", "52.369098335256972"
    assert F(LOWER) < F(fine_at) < F(original_margin_before) < F(original_margin_at) < F(UPPER)
    original_margin_before_charge = MIX*(F(original_margin_before)/PPM-OLD_PRE+ETA)
    assert 0 < original_margin_before_charge < MIX_ALLOWANCE
    return dict(
        exact_grid_refinement={
            "earliest_grid_bound": audit_grid_pair(
                "52.369098335255739", fine_at, F(1, 10**21), F(1, 10**13),
                THRESHOLD, lower, audited_rows, nominal, kappa),
            "original_margin": audit_grid_pair(
                original_margin_before, original_margin_at, MARGIN, MIX,
                THRESHOLD+MARGIN+original_margin_before_charge,
                lower, audited_rows, nominal, kappa),
        },
        exact_threshold_ppm=UPPER,
        exact_threshold_raw_radius=str(upper_radius),
        converse_risk_strictly_above=str(THRESHOLD + MARGIN),
        mixed_test_mass=str(T),
        mix_risk_allowance=str(MIX_ALLOWANCE),
        exact_joint_mix_coupling_bound_at_anchor=str(MIX*(upper_radius-OLD_PRE+ETA)),
        old_row_max_raw_tv=str(max_old_tv),
        old_pre_report_raw_radius=str(OLD_PRE),
        root_mixture_lambda_closed_interval=["0", str(MIX)],
        mixed_neutral_mass=str(nominal[-1]+MIX*ETA),
        mixed_neutral_mass_each_label=str((nominal[-1]+MIX*ETA)/17),
        row_interval_extremes=[
            rows_at(radius, audited_rows, nominal, kappa)
            for radius in (lower_radius, upper_radius)
        ],
        exact_comparisons=comparisons,
    )


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.set_int_max_str_digits(20_000)
    reference = run_path(str(HERE / "flat-product-phase-r125-converse.py"))
    endgame = run_path(str(HERE / "flat-product-phase-r119-exclusion.py"))
    authenticated = endgame["authenticated"]
    for name, digest in endgame["SOURCES"].items():
        authenticated(HERE / ("flat-product-phase-" + name), digest)
    authenticated(reference["SOURCE"], reference["SOURCE_SHA"])
    capture = authenticated(reference["CAPTURE"], reference["CAPTURE_SHA"])
    assert reference["ANCHOR"] == S
    lower, anchor = reference["check_anchor"](capture, endgame)
    plan = (
        ("52.36909833", F(0), False),
        ("52.36909834", F(0), True),
        ("52.36914031", ETA, False),
        ("52.36914032", ETA, True),
    )
    checks = [
        evaluate(ppm, eta, THRESHOLD, lower, success)
        for ppm, eta, success in plan
    ]
    result = {
        "reference": anchor,
        "lower_reference_risk": str(lower),
        "checks": checks,
        "subrow": audit_subrow(lower),
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
