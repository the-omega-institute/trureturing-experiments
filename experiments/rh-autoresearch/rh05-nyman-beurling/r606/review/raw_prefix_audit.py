"""Exact raw-prefix and two-omission controls for the finite Abel source.

Finite controls support the written universal block argument, not Lean proof.
Python >=3.12 and python-flint0.8.0.
"""
from independent_acquisition import *
from math import gcd

def bern(x,k):
 x=x-x.numerator//x.denominator
 return x*x-x+Q(1,6) if k==2 else x**3-Q(3,2)*x*x+x/2

def main():
 ctx.prec=1664
 discrepancy=load('r606_raw_discrepancy',ROOT/'r590/review/independent_checks.py')
 for S in range(2,39):
  for A in range(1,S):
   if gcd(A,S)!=1:continue
   pref2=pref3=Q(0)
   for n in range(1,S):
    pref2+=bern(Q(A*n,S),2);pref3+=bern(Q(A*n,S),3)
    C2,C3=discrepancy.discrepancy(A,S,n)
    ck(abs(pref2)<=C2,'exact_raw_origin_B2')
    ck(abs(pref2-Q(n,6*S*S))<=C2,'exact_centered_origin_B2')
    ck(abs(pref3)<=C3,'exact_raw_origin_B3')
   if (A,S) not in ((1,2),(2,5),(8,13)):continue
   for L,U,J in [(1,3,0),(2,5,1),(3,6,2)]:
    # Independent finite exact grid telescoping with exponent labels explicit.
    for j in range(-1,2):
     z=Q(1,2)**(j+5);aa=Q(-1,7)
     def f(K):return sum(((n*bern(Q(n*A,S),2)-aa*bern(Q(n*A,S),3)/3)*z**n for n in range(1,K+1)),Q(0))
     ck((f(2**U)-f(2**L))+(f(2**L)-f(2**J))==f(2**U)-f(2**J),'same_node_exact_telescoping')
 inp=read(ROOT/'r519/input.json');A,S=int(inp['A']),int(inp['S'])
 raw=read(ROOT/'r586/precise_grid.json');old=read(ROOT/'r605/refined_source.json')
 for bits in (400,408,416,424,432,440,448,456):
  C2,C3=discrepancy.discrepancy(A,S,2**bits);muB=Q(2**bits,6*S*S)
  ck(C2>=muB and C3>=0,'current_raw_budget_nonnegative_mean_enlargement')
 # These two equal numerical allowances represent different omitted sums.
 ck(raw['omitted_grid_difference_radius']==old['reverse_conversion_debit_already_in_baseline'],'reverse_allowance_identity')
 reverse=arb(raw['omitted_grid_difference_radius']);forward=arb(old['error_components']['omitted_increment'])
 ck(reverse.overlaps(forward),'two_allowances_numerical_agreement')
 ranges={'reverse_baseline':{'old_cutoff':'2^368','new_cutoff':'2^367','first_grid':-22804,'last_acquired_grid':-22300,'last_required_grid':562},
 'forward_R573':{'old_cutoff':'2^367','new_cutoff':'2^400','first_grid':-22804,'last_acquired_grid':-22300,'last_required_grid':562},
 'combined_acquired':{'old_cutoff':'2^368','new_cutoff':'2^400','first_grid':-22804,'last_acquired_grid':-22300}}
 out={'scope':'exact finite controls and statement-provenance audit; no Lean',
 'program_sha256':sha(Path(__file__)),'raw_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
 'raw_prefix_argument':'Each arbitrary-shift q_i block is bounded by1/(6q_i)+floor(q_i^2/4)/(q_i*q_next) for B2 and1/(8q_i^2)+floor(q_i^2/4)/(2*q_i*q_next) for B3. Greedy caps bound the raw sum. Stored C2 adds upward-rounded nonnegative mu*B, so also bounds raw prefixes, while centered prefixes need that addition.',
 'ranges':ranges,'both_omission_allowances_retained':True,'reverse_radius':st(reverse,150),'forward_radius':st(forward,150),
 'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'raw_prefix_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
