# Exact quadratic patch projectors

This is an all-input mathematical proof of the Python component,
together with its source correspondence. Its grade is manual mathematics
plus separately reported bounded executable evidence. It is not a Lean
theorem, an import-closure audit, a full Parameters/Data producer, or a
physical measurement result. New formal verification remains OPEN.

## Contract and representation

For every pair of integers M,q >= 1 let

    A_M = Z[C]/(C^2-C+M),  R_(M,q) = A_M/q A_M,
    c = [C],  cbar = 1-c.

Monic polynomial division gives the unique normal form A+bc in A_M and
unique coefficients modulo q in R_(M,q). This remains true for q=1,
whose only normal form is (0,0) and in which 0=1. The involution star
fixes integers and sends c to cbar: the defining polynomial is invariant
under C -> 1-C. Thus star(A+bc)=(A+b)-bc, star^2=id, and c*cbar=M.

The function `selectors(M,q)` returns e and f as two lists of canonical
integer coefficients in [0,q). Its executable interface takes built-in
positive integers, rejects bool/non-integers with TypeError and nonpositive
integers with ValueError. The CLI takes two nonempty ASCII decimal strings
of positive value and prints one JSON object. It disables the interpreter's
decimal digit ceiling, paying actual finite conversion costs. The JSON
contains the inputs, schema, e, f and the certificate described below.

For every maximal ideal m of R_(M,q), let R_m denote its finite local
factor, including its entire nilpotent thickness. The required values are:

| Factor condition | e | f |
| --- | --- | --- |
| c belongs to m | 1 | 0 |
| cbar belongs to m | 0 | 1 |
| neither belongs to m | 0 | 0 |

The first two conditions cannot coexist, since c+cbar=1. No factors exist
when q=1. Equivalently one may first split q into its full rational prime
powers and then split each finite ring into its local factors. This
contract includes every prime and power, regardless of splitting,
ramification, repeated roots, or odd/dyadic characteristic.

The outputs satisfy e^2=e, f^2=f, ef=0, star(e)=f, star(f)=e. Their sum
is the rational support idempotent for the primes of q dividing M, not
necessarily the identity of R_(M,q). For every q | Q the canonical
reduction sends e_(M,Q),f_(M,Q) to e_(M,q),f_(M,q). Therefore these are
one coherent family, rather than independent choices of roots or lifts.

## Algorithm, termination, and integer split

The implementation works with M mod q; all divisors R of q have the same
gcd with M and with M mod q. Initially B=1,R=q. Repeatedly compute
g=gcd(R,M); if g>1 replace B,R by B*g,R/g. Each successful iteration
preserves BR=q and reduces R by at least two. There are at most
floor(log2 q) successful iterations, plus one final gcd. For q=1 the
initial reduction M mod q and final gcd are both defined.

Fix a prime p of q, and write v_p(q)=k. If p does not divide M it never
enters a gcd and its full power stays in R. If p divides M, an iteration
with v_p(R)>0 removes min(v_p(R),v_p(M)) positive copies. At termination
none remain in R. Consequently

    B = product_(p|q, p|M) p^v_p(q),  R=q/B,
    gcd(B,R)=1,  gcd(R,M)=1.

This reasoning proves completeness of the split without doing that prime
factorization in the executable. In particular shared primes, high powers,
and unit tails are not discarded. B=1 precisely when gcd(M,q)=1. In that
case e=f=0 and the dormant certificate fields are zero, with R=q; this
includes q=1 and the case M=1 for every q.

When B>1 choose a=bit_length(B). Since B<2^a, every v_p(B)<a. Every
p|B divides M, so v_p(M^a)>=a>v_p(B), and B divides M^a. The program
does not construct the integer M^a.

## Quadratic powers, inverse, CRT, and certificate

Pair multiplication follows from c^2=c-M:

    (A+bc)(D+ec) = (AD-Mbe) + (Ae+bD+be)c.

`_multiply` performs exactly this operation and reduces both coefficients.
`_power_c` uses binary exponentiation: the loop invariant is
result * base^remaining = c^a; an odd bit first absorbs base into result,
then halving and squaring preserves it. Skipping the last unnecessary
square changes no result. Thus it returns X=c^a modulo B. Star gives
Y=cbar^a, and D=X+Y is a scalar. To see scalar integrality before any
modulus, put D_n=c^n+cbar^n. Then D_0=2, D_1=1 and

    D_n = D_(n-1) - M D_(n-2)  (n>=2),

because c and cbar each satisfy T^2-T+M=0. Equivalently, if X=A+bc,
D=2A+b. For every p|B, M=0 mod p, so D_n=1 mod p for n>=1.
Therefore gcd(D_a,B)=1, even at p=2, and the program's modular inverse
h exists. Set, in R_(M,B),

    eB=h*Y, fB=h*X.

They sum to 1. Their product is h^2*(c*cbar)^a=h^2*M^a=0 modulo B.
It follows that eB^2=eB and fB^2=fB. Since h is a scalar and star swaps
X,Y, star(eB)=fB.

The second inverse also exists, since gcd(R,B)=1. The scalar

    w = R*(R^(-1) mod B) mod q

is 1 modulo B and 0 modulo R, including R=1. Coefficientwise CRT
extends eB,fB by zero on R: the output is e=w*eB, f=w*fB modulo q.
If a coefficient lift is changed by a multiple of B, multiplication by
w changes it by a multiple of q, since R|w. Hence the extension is
well-defined. The integer CRT is an isomorphism also for the monic
quadratic quotient. This proves globally e+f=w, ef=0, idempotence and
the star identities. Neither inverse is ever requested with modulus 1;
the B=1 branch covers all trivial inversions explicitly.

The certificate contains B,R,a,X's two coefficients,D mod B,h,w. It
can be checked without factoring: verify positivity, BR=q, gcd(B,R)=1,
gcd(M,R)=1; for B>1 verify a>=1, M^a=0 mod B by modular powering,
X=c^a by polynomial reduction, D=2X_0+X_1 mod B, Dh=1 mod B, and
w=1 mod B, w=0 mod R. Check the e/f coefficient equations and their
canonical ranges. The executable chooses the documented a=bit_length(B).
For B=1 check all dormant fields and both outputs are zero. These finite
equalities imply the same proof of correctness even for a certificate
using another sufficient positive a. A missing or false equality supplies
no certificate. The tests check these equalities with separate polynomial
convolution/long division and linear monomial multiplication.

## Full local factors and uniqueness

Consider p^k || q. If p does not divide M, c*cbar=M is a unit in
R_(M,p^k). In a commutative ring each factor of a unit is a unit, so
neither belongs to any maximal ideal. Both outputs are identically zero
in this entire ring. This includes irreducible, split and ramified
quadratic factors, and all their nilpotents.

If p divides M, modulo p the polynomial is C(C-1), with distinct roots
0,1 (also at p=2). Each root lifts uniquely from p^j to p^(j+1):
writing r'=r+t*p^j, the required equation modulo p^(j+1) is

    (f(r)/p^j) + t*(2r-1) = 0 mod p.

Its slope 2r-1 is -1 or 1 mod p and hence a unit. This proves existence
and uniqueness at every j and retains the full power k. The two lifted
roots r0,r1=1-r0 differ by a unit, and
f(C)=(C-r0)(C-r1) modulo p^k. Polynomial CRT therefore gives

    R_(M,p^k) ~= (Z/p^k) x (Z/p^k),

by evaluation at r0,r1. In the first factor cbar is a unit and
c^a=M^a/cbar^a=0; hence X=0,Y=D and e=1,f=0. In the second factor
the roles reverse. Equality is modulo p^k, not only modulo p.
These two evaluations determine every coefficient pair since r1-r0 is
a unit. Together with the zero tails, this proves the contract and its
uniqueness for all q.

For q|Q, reduce the outputs at Q. Every prime-power branch at q is the
reduction of the same labelled branch at Q: the roots congruent to 0
and 1 mod p are unique at all powers. Zero tails reduce to zero. Thus
the reductions satisfy the unique contract at q, proving refinement.
Reduction to q=1 is its unique zero pair. This argument does not require
the intermediate B or exponent a to be unchanged by refinement.

## Attachment to the pinned source

The source references are in `the-omega-institute/trureturing` at revision
`e0a561f4679ff4ff5ef8ccd515f2888cbace31c2`:

| Repository path | SHA-256 |
| --- | --- |
| D5/S3/Zeros/GRH/New/Data/Different.lean | 6e8c2a5cf02137edae24fe634d02633c755b6ce36967d6c26cec18db2f6baa20 |
| D5/S3/Zeros/GRH/New/Data/WeilDataOfE.lean | 955af2f715d1fddbfb60da853f6a5634fa1d14363e52f4d1d0a0ea03f12a780e |

The revision is supplied source provenance; no live Git check is claimed.
Both source headers attribute adapted code to `lsernau/grh-lean` revision
`72fead102f663d5c7a407964a13dc0cf9d977207`, under Apache 2.0, with
notice and attribution at `docs/reports/third-party/grh-lean/` in the
pinned repository. The Python implementation and manual proof are
independently written arithmetic; they copy no Lean proof body.

In `D5/S3/Zeros/GRH/New/Data/Different.lean`, `Parameters` at line 37
has the literal N0,d constraints;
`instHeegD` supplies d=7 mod 8. Thus M=(d+1)/4 is an integer >=1.
`c₀InE` at line 282 is the actual included c0 in O_(P.E s).
`c₀InE_mul_one_sub` at line 302 states c*(1-c)=M and
`star_c₀InE` at line 305 states star(c)=1-c. Therefore evaluation C->c
defines a ring homomorphism from A_M to the ACTUAL O_E, commuting with
star, and modulo every q. Injectivity, a field embedding, a basis of
O_E, and cyclotomic irreducibility are not needed for this leaf.

In `D5/S3/Zeros/GRH/New/Data/WeilDataOfE.lean`, `Parameters.α` at
line 214 defines its patch using

    e_source = idem {w | c₀InE P s belongs to w.1}.

It applies the inverse actual `relDifferentGen` on that patch and 1
elsewhere. The actual `instWeilDataE` at line 239 uses this alpha;
it is not a generic WeilData interface with unspecified c. Its star
patch is f_source, supported on the places containing 1-c. Here `idem`
has its componentwise characteristic-idempotent meaning, as used by
the `idem_apply` simp rule in the pinned
`D5/S3/Zeros/GRH/New/Data/WeilDataOfE.lean`. The defining imported
`idem` body is not included in the source bodies examined here; its
componentwise interpretation is the manual source contract for this
attachment. This semantic attachment is manual source evidence, not a
fresh compiler/import-closure verification. Let w be
ANY finite prime of O_E dividing qO_E, and let k=v_w(q), retaining
the entire ramification multiplicity. Its residue characteristic p
divides q. If p does not divide M, both c and 1-c are units at w;
the evaluated outputs and source patches are all zero at w modulo
w^k. If p divides M, primality and c*(1-c)=M imply exactly one
belongs to w. In the finite local ring O_E/w^k the complementary
element is a unit. Since B contains the full p-power of q,
B belongs to w^k; and B|M^a implies M^a=0 in this local ring.
Thus when c belongs to w, c^a=M^a/(1-c)^a=0 and the evaluated
outputs are exactly 1,0 modulo w^k. The other case swaps them.
The CRT weight is 1 in these B-supported local rings. This argument
allows arbitrary ramification index and residue degree in E/K/Q.

Consequently evaluation of e,f matches red_q(e_source),
red_q(star(e_source)) at EVERY prime-power factor of qO_E. These
are residues of the actual integral finite-adele patches: at places
not dividing q, the ideal q is a local unit and imposes no residue
condition. Equivalently the difference from the evaluated integral
lift lies in q*Ohat at all places. The argument uses the identities
and the literal `idem` interpretation, not a new selected c, a
factorization oracle, or any expanded cyclotomic setup. Primes of
M outside N1 remain in support when q requests them. No restriction
to primes dividing N1, no conjugate-disjoint NameModulus hypothesis,
and no coprimality of q with N1*d is imposed.

The source correspondence has manual grade. Only the quoted
quadratic identities and patch definition are needed for this leaf;
the broader proposed cleared-lambda, trace, inverse-frame and
character algorithms are not implemented or executed here. Supplying
these selectors does not supply lambda, a chosen generator, the
actual frame/argument residues, splitting-character values, a row
family, primeError, or a remainder. The established classical RH
reference is `riemannHypothesis : RiemannHypothesis` in
`D5.S3.Zeros.GRH`. This leaf uses no RH consequence or RH proof
step; it makes no new claim about that theorem's verification.

## Costs, precision, and verification boundary

Let m=bit_length(M), n=bit_length(q), including n=1 for q=1. There
is one initial reduction of the m-bit input modulo q. After that,
all residue arithmetic has O(n)-bit operands (intermediate products
have at most a constant multiple of n bits). There are at most n
successful saturation iterations plus one final gcd, at most n
exact divisions and products, O(log(n+1)) pair multiplications in
binary powering, two modular inverses when B>1, and constant many
CRT/normalization operations. In the arithmetic cost model this is

    Div(m,n) + O(n*(GCD(n)+Div(n,n)+Mul(n))
                 + log(n+1)*MulMod(n) + Inv(n)).

Under schoolbook multiplication/division and Euclidean inversion, a
loose sufficient bit bound is O((m+n)^2+n^4), including input/output
conversion under quadratic digit conversion. The n^4 term allows n
gcds, O(n) Euclidean divisions each, and O(n^2) work per division;
it is deliberately conservative and not a measured performance law.
The executable delegates integer arithmetic to Python; these are
algorithm/model bounds, not a certified complexity analysis of a
particular interpreter. No speed comparison is claimed.

The algorithm stores a constant number of input, residue, exponent,
and certificate integers, O(m+n) live integer bits in the arithmetic
model, plus the resident program, interpreter and integer-operation
workspace. Under ordinary Euclidean/schoolbook routines that workspace
is O(m+n) bits; the actual Python allocator/peak RSS is unmeasured.
The API result itself has O(m+n) bits, because it echoes M,q and a
constant number of <=q coefficients/witnesses plus a<=n. The four
projector coefficients alone have at most 4n bits. JSON/decimal
output has O(m+n) characters; string parsing/rendering adds that
space. Repeated queries pay repeated work, loading and output; no
cross-query cache, random choice, factor table or external supplier
is hidden in PROGRAM space. The checker's polynomial evaluation
cost must also be paid when certificates are consumed.

All arithmetic is exact integer/modular arithmetic. Algebraic error
is zero; there is no floating-point approximation, p-adic precision
truncation, or probability of correctness. The finite input size
does not bound total resources uniformly over all integers; memory
or host interruption can prevent completion and is not a valid
output. No huge actual Parameters/cyclotomic basis is generated,
and no bound polynomial in a succinct source exponent s is asserted.
There are no samples or physical clock operations. Native horizon,
copies, rare-event conditioning, source-once Cauchy prior, own-mean
P8, fixed h, full-history P7, detector and consumer restrictions remain
exactly in force and are unused by this component.

`test_quadratic_selector.py` is an independent bounded behavioral
oracle, not independent authorship/review. It factors only its finite
test moduli, enumerates root-lift digits and evaluates both selectors
at full prime powers. Zero tails are checked coefficientwise, so
ramified/nonreduced tail factors are included. It also checks
certificates by separate convolution/monic polynomial division,
idempotence, orthogonality, star, refinement, actions on all elements
of small rings, API rejection and real CLI execution. Finite tests
cannot replace the all-input manual proof or fresh Lean/source review.
