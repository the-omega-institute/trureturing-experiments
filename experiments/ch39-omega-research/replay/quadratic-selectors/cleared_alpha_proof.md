# Finite cleared-alpha supplier

This component supplies exact finite quotient representatives with an all-input
manual algebra and source-correspondence proof, supported separately by bounded
Python execution. The construction combines the cyclotomic complement identity
with the quadratic selectors in `quadratic_selector.py`. These are reused
mathematical ingredients. The evidence for this supplier consists of manual
mathematics and bounded execution; it includes no Lean verification or physical
measurement result.

## Input and output

Use Python 3.12+ and the standard library. Place `cleared_alpha.py` beside the
byte-identical `quadratic_selector.py` and import

    from cleared_alpha import cleared_alpha, cyclotomic_data
    result = cleared_alpha(N, M, q)

Every input must have built-in type int and be positive. Bool and other types
raise TypeError; nonpositive integers raise ValueError. No mathematical size
cutoff is imposed. Resource exhaustion or interruption is not a successful
answer. The finite-input algorithm is uniform; it takes no source object,
factorization, residue oracle, advice table, supplied polynomial or cache.

Put F=Phi_N in Z[Z], m=phi(N), and

    T_q = (Z/q)[Z,C]/(F(Z), C^2-C+M).

The ordered presentation coordinates are

    [a_0,...,a_(m-1),b_0,...,b_(m-1)]
       = sum a_i Z^i + C sum b_i Z^i.

Repeated monic division gives unique coordinates in this presentation, including
over composite moduli. Every vector always has length 2m, including q=1, and
every entry is the built-in integer in [0,q). Integer m is retained even though
the polynomial over the zero ring has no nonzero leading coefficient.

The result has exactly these fields:

| Field | Meaning |
| --- | --- |
| schema | the string cleared-alpha-v1 |
| N,M,q | the input integers |
| degree | m, computed from integer F |
| phi | all m+1 signed integer coefficients of F, increasing degree |
| selector | the selectors(M,q) result, including its certificate |
| A | N+(U-N)e |
| B | 1+(G-1)e |
| A_star | N+(star(U)-N)f |
| B_star | 1+(star(G)-1)f |

Here Q=(Z^N-1)/F, G=F', U=rem_F(ZQ), and e,f are the oriented selectors from
the imported module. Constants in these equations occupy coefficient zero only.
The separate `cyclotomic_data(N)` API returns exactly phi, complement, G, U.
Its phi and complement are trimmed monic integer polynomials; G and U have
length m and signed integer coefficients, padded by trailing zeros. Complement
has degree N-m and is 1 when N=1. These arrays are newly constructed on each
call. Result dictionaries/lists are ordinary mutable Python values; correctness
describes returned values before a caller changes them.

The CLI is `python3 -B cleared_alpha.py N M q`. It accepts exactly three
nonempty ASCII decimal strings of positive value. Leading zeros are accepted;
signs, whitespace, non-ASCII digits, decimal points and additional/missing
arguments are rejected by argparse with exit 2 and no stdout. The ordinary
help option exits 0. CLI main disables Python's decimal digit ceiling, pays
actual conversion costs, and prints one JSON object followed by newline, with
keys sorted. There is no custom wire decoder or claim to validate arbitrary
received JSON. The API itself does not change the interpreter's conversion
setting; callers serializing enormous API integers must pay/enable conversion.
Errors during computation or delivery do not constitute a returned result.

These are presentation elements for every positive N,M,q. Generic triples do
not instantiate the source Parameters structure. Source interpretation below
is a separate statement with its complete source hypotheses. No standalone
certificate verifier is delivered. The integer polynomial fields and selector
witnesses aid inspection; a dictionary, a hash, or AB=N alone does not certify
an untrusted answer or identify the source.

## Finite construction and polynomial identification

`cyclotomic_data` scans the entire finite interval 1..N, retaining exactly the
positive divisors of N in increasing order. For each retained d it starts with
Z^d-1 and divides successively by the already constructed polynomials for
every proper divisor e of d. Every such e also divides N, is smaller than d,
and is present. No integer factorization is computed or requested.

In the identified Mathlib Basic source, `Polynomial.cyclotomic` is obtained from
the standard integral cyclotomic, rather than the modified product of primitive
roots in an arbitrary coefficient ring. `prod_cyclotomic_eq_X_pow_sub_one`
states the divisor-product identity, and
`cyclotomic_eq_X_pow_sub_one_div` identifies the corresponding monic quotient.
Induction through the increasing divisor list therefore identifies each
constructed polynomial with the actual integer Phi_d. In particular F is
Phi_N, not an arbitrary monic factor of Z^N-1. The needed monicity and degree
are `cyclotomic.monic` and `natDegree_cyclotomic`.

The long-division routine keeps dividend = divisor*quotient + remainder.
Its divisor has leading coefficient 1. Subtracting the leading monomial
multiple cancels the highest term; trimming lowers degree. Integer coefficients
stay integral and the loop terminates. The resulting remainder has smaller
degree, so monic division uniqueness identifies both arrays. `_exact_divide`
requires remainder [0] with an explicit ArithmeticError on failure, independent
of Python assertion settings. The preceding induction ensures that failure
does not occur for valid completed computations. Dividing successively by
monic factors is exact because each partial product divides Z^d-1 over Z.

The same operation supplies the exact complement Q, the literal derivative
list `[i*F_i for i=1..m]`, and U as the canonical remainder of ZQ. It does not
choose some element merely satisfying a product equation. Differentiation gives

    Z F' Q - N = F (N Q - Z Q'),

using FQ=Z^N-1. Hence G*U=N in Z[Z]/F and in every T_q. This identity does
not divide by N, G, 2, the discriminant, or any residue-class nonunit. It
survives all cyclotomic nilpotents at primes dividing N. Under a characteristic
zero source evaluation with G nonzero, it also gives U=N/G in that field.

All loops are finite and input-derived. No tests, test factorization or rational
inverse oracle participate in production. Successful interpreter execution is
subject to finite host memory, address space, integer representation and output
capacity; no finite machine promises to complete every arbitrarily large input.

## Selectors and assembly

The dependency is used by import, without copying or reimplementing it.
Its SHA-256 is e1f81e9ba6f7d9ecf267b1ab1a3d3c380794dc7bea268c19ad15346822277fd5.
Its full proof is `quadratic_selector_proof.md`. In brief, repeated gcd
saturation splits q=Bsat*R into coprime factors, with all Bsat-primes dividing
M and gcd(M,R)=1. For a=bit_length(Bsat) when Bsat>1, Bsat divides M^a.
In the quadratic quotient c(1-c)=M; D=c^a+(1-c)^a is an integer unit
modulo Bsat. The module sets e=D^-1(1-c)^a and f=D^-1*c^a there, and
extends both by zero on R by coefficientwise CRT. The Bsat=1 branch returns
zeros, without attempting an inverse modulo 1.

At every full local factor, e is 1 where c lies in the maximal ideal and 0
elsewhere; f is 1 where 1-c lies in it and 0 elsewhere. Their supports are
disjoint. They are idempotent, ef=0, and star(e)=f for star(c)=1-c. Their
sum is the M-support idempotent, not necessarily 1. These properties extend
to the tensor quotient T_q: all equalities are polynomial identities modulo
the relations, so adjoining Z introduces no separability assumption. On a
quadratic tail where M is a unit the entire projector vector is zero, including
nonreduced tails. The dependency certificate has the semantics given in
`quadratic_selector_proof.md`; the supplier does not run a certificate verifier.

`_patch(poly,scalar,projector,q)` forms delta_i=poly_i-scalar*[i=0],
then emits the two blocks scalar*[i=0]+e0*delta_i and e1*delta_i, reduced
modulo q. This is exactly the stipulated assembly, with constant terms placed
only at degree zero. The same routine with f and conjugated polynomials
produces the starred outputs. Since e(1-e)=0 and GU=N, multiplication gives
AB=N in T_q. This is a consistency identity, not identification of an inverse
of A when N is a nonunit. B is the alpha inverse only after the actual source
identification below. In particular q sharing N is fully admitted.

## Star and refinement

Star fixes integers and sends C to 1-C and Z to Z^-1=Z^(N-1). The quadratic
relation is preserved. Inversion permutes primitive Nth roots over C, so for
N>1 the reciprocal polynomial of Phi_N is itself. For N=1 the reciprocal
of Z-1 is its negative. In both cases the ideal (Phi_N) is preserved under
Z inversion, giving an involution over Z before any modulus. Z is a unit
because F divides Z^N-1. No coefficient-ring domain or separability is needed
after reduction.

The code implements a more compact equivalent inverse. F_0 is 1 for N>1
(`cyclotomic_coeff_zero`), and -1 for N=1 (`cyclotomic_one`). Set

    v = -F_0*(F_1+F_2 Z+...+F_m Z^(m-1)).

Then Zv=-F_0*(F-F_0)=1 modulo F. If h has degree <m, multiplication by
Z^-1 is h_0*v + sum_(i>=1) h_i Z^(i-1). `_star_z` uses exactly that
companion step in Horner evaluation of poly at v, taking m steps with m
coefficients each. This proves its return is star(poly), including N=1 and
q=1. Combining it with f=star(e) conjugates both generators. Conjugating
only C or only Z would give a different answer.

For fixed N,M and q dividing Qlarge, reduction of integer F,G,U commutes
with arithmetic; the imported selectors reduce to the selectors at q.
The formulas therefore reduce coefficientwise to all four outputs at q.
Witnesses, saturation exponents and CRT weights need not be identical across
moduli. This is modulus refinement for a fixed presentation. It asserts no
transport when changing s, P or field towers.

## Actual source interpretation

The source snapshot places all three project owners at trureturing
revision 8f4f40b37b7c5f09c1aba441455d4c430b6ffee8, and the Mathlib Basic
owner at revision 56a005855ea17e0b0958f73ec801ae140b0a1679. The source
correspondence is limited to this identified snapshot. The project
headers attribute adapted Lean to lsernau/grh-lean revision
72fead102f663d5c7a407964a13dc0cf9d977207, Apache 2.0, with existing notices
under docs/reports/third-party/grh-lean/. Mathlib Basic credits Riccardo Brasca
under Apache 2.0. This Python and exposition are independently written
arithmetic, without copied Lean proof bodies.

The defining source files have these identities:

| Owner | SHA-256 |
| --- | --- |
| D5/S3/Zeros/GRH/New/Data/Different.lean | 6e8c2a5cf02137edae24fe634d02633c755b6ce36967d6c26cec18db2f6baa20 |
| D5/S3/Zeros/GRH/New/Data/WeilDataOfE.lean | 955af2f715d1fddbfb60da853f6a5634fa1d14363e52f4d1d0a0ea03f12a780e |
| D5/S3/Zeros/GRH/Lib/Adelic/Adeles/AdeleIdempotent.lean | 0c7aba42177f121a10c8c0fcb3abac1815c4f8e87ddfcafa0957ad56c267e4ec |
| Mathlib/RingTheory/Polynomial/Cyclotomic/Basic.lean | e3583e6c3d597e3a0a9b73fee92f529199175067f03280a83e9a06d8b23b34ea |

Quantify over every literal P:Parameters, every s:Nat, and every positive q.
The Parameters fields require 18480|N0, d prime, N0|2(d+1), and not N0|(d+1).
Set exactly

    N = P.N1 s = P.N0 * 3^(Nat.log 3 s+5) * 2^s,
    M = (P.d+1)/4,
    c = P.c0InE s, z = P.zetaInt s,
    g = P.relDifferentGen s,
    E = P.E s.

Here Nat.log 3 0=0; s is a natural number, not an approximate logarithm input.

The source proves N0 nonzero, d=7 mod 8, d>64, coprime(N,d), and every
prime of N divides M (`dvd_norm_c0`). These consequences retain their actual
Parameters hypotheses. This component does not validate raw N0,d,s or acquire
an opaque P, and it does not claim arbitrary positive triples satisfy them.
No rad(N) subset rad(M) condition is needed for the two generic formulas;
stronger original Weil-data valuation properties retain the source conditions.

Different's `c0InE_mul_one_sub` gives c(1-c)=M; `star_c0InE` gives star(c)=1-c.
`isPrimitiveRoot_zetaInt` makes z a primitive Nth root. `map_cyclotomic_int`
and `isRoot_cyclotomic` identify F(z)=0, and coefficientwise differentiation
and evaluation identify the computed G(z) with the literal `relDifferentGen`.
This is the exact derivative, with no arbitrary associated-unit rescaling.
Different's `relDifferentGen_ne_zero` gives g nonzero. Hence evaluation

    Z[C,Z]/(C^2-C+M,F) -> O_E,  C->c, Z->z

is a homomorphism with G->g and U->N/g. The source's `star_ζ` and
`star_zetaInt_pow_mul` give star(z)=z^-1, so evaluation commutes with star.
Only this homomorphism is used: no O_E basis, injectivity, surjectivity,
isomorphism, new field embedding or faithful row action is required.

AdeleIdempotent's actual `idem` body is 1 on the specified set and 0 outside;
`idem_apply` states this definition, and `star_idem` pulls the set back by
conjugation. In WeilDataOfE, `Parameters.α` takes

    e_source = idem {w | c in w.1}
    alpha = e_source/g + 1-e_source.

Unfolding Units.map at each finite place gives exactly that formula and
alpha^-1=e_source*g+1-e_source. This is the alpha used by
`Parameters.instWeilDataE`, not an unspecified generic WeilData choice.
`inv_α_mem` and `N1_mul_α_mem` also record the relevant integrality in source.

For completeness fix any w dividing qO_E, with k=v_w(q), including the full
ramification multiplicity. If its rational prime p divides R, M is a unit in
the local quotient and neither c nor 1-c lies in w; both the selectors and
the source patches are zero. If p divides Bsat, exactly one of c,1-c lies
in w. Its complement is a unit. Since Bsat divides M^a and has exactly the
full p-power appearing in q, M^a=0 modulo w^k. Thus c^a=0 on the c-branch
and (1-c)^a=0 on its conjugate. Normalization by D and the CRT weight gives
the exact local patch 1 or 0 modulo w^k, not merely modulo w. This holds for
arbitrary residue degree, ramification index, dyadic powers and nilpotents.
All primes of M outside N are retained; there is no truncation to N-support.

Evaluating A and B now yields respectively

    red_q(N*alpha), red_q(alpha^-1),

in integral finite adeles modulo q*Ohat, and the other two vectors give their
stars. Equivalently any evaluated integral lift differs from the appropriate
integral finite adele by q*Ohat. At places not dividing q the rational integer
q is a local unit and places no residue restriction. This source identification
uses literal definitions and the integral polynomial equality, not AB=N as a
substitute for invertibility at nonunit N. All-source applicability here is a
manual argument about the identified source definitions.

## Degenerate cases and precision

For N=1, F=Z-1, Q=G=U=1, so all four formulas are 1 before reduction.
For M=1, e=f=0, so A and A_star are N, B and B_star are 1. For q=1 every
vector is the length-2m zero vector. These are generic-domain conclusions;
N=1 and M=1 are not actual Parameters instances. Nothing excludes q sharing
N, primes with repeated cyclotomic roots, ramified quadratic tails, off-N
M-support or arbitrary high powers.

No unscaled alpha API is advertised. If gcd(N,q)=1, multiplying A_q by the
scalar inverse of N recovers its integral q-local residue. In general the
source alpha modulo q*Ohat has the fractional name (N,A_(Nq)): take an
evaluated lift of the numerator modulo Nq and divide it by N in finite
adeles. This is well-defined modulo q*Ohat. Locally numerator precision is
k+v_w(N) to obtain k digits after division. In particular q=1 zero outputs
do not imply alpha modulo Ohat is zero; numerator modulo N is needed.
Do not invert N modulo a non-coprime q or perform coefficientwise division
based on source integrality through a possibly nonfaithful presentation.
N is a sufficient clearing denominator, not claimed minimal. Additional
arguments with denominator F0 require numerator precision N*F0*q and their
own coherent residues and integrality evidence; this component supplies none.

## Work, space, input and delivery accounting

Use numeric expanded N, m=phi(N), t=#divisors(N), LN=bit_length(N),
b=bit_length(M), n=bit_length(q) (at least 1). Let H bound signed coefficient
bit lengths throughout integer setup, including multiplication/subtraction
temporaries and U reduction. Let HF bound the returned coefficients of Phi_N.
These heights are actual arithmetic quantities, not free advice. Every query
rebuilds setup; no cross-query cache or hidden precomputation is present.

The divisor scan pays N remainder tests on O(LN)-bit integers and stores t
divisors. The table loop pays at most t^2 divisibility tests and t^2 monic
divisions. Every division uses at most O(N^2) integer multiply/add steps and
O(N) coefficient cells; the final complement and U reductions fit this bound.
Thus a loose sufficient schoolbook/Euclidean bit bound for setup is

    O((N+t^2)*LN^2 + N^4*(H+1)^2).

This is deliberately conservative, not a complexity certification of Python.
The stored divisor polynomials occupy sum_(d|N)(phi(d)+1)=N+t coefficient
cells. Only O(N) additional integer polynomial cells are live in division and
the returned setup. Coefficients of any completed divisor polynomial or Q are
elementary symmetric sums of subsets of at most N complex roots of absolute
value 1, so their absolute values are at most 2^N. This supplies HF<=N+2.
Within one long division, at most O(N) leading eliminations grow height by
at most O(N+log(N+2)) per elimination; each successive exact division starts
again from a completed quotient with the root-subset bound. U reduction has
at most O(N) such eliminations too. Consequently a sufficient uniform bound
is H=O(N^2+N*log(N+2)+1); explicit actual H may be much smaller. The setup
bound is in expanded N, not polynomial in LN or binary length of s.

The reused selector pays one M mod q reduction, at most n successful gcd
saturation steps plus a final gcd, and O(log(n+1)) quadratic products and two
inverses if Bsat>1. Its arithmetic bound is

    Div(b,n) + O(n*(GCD(n)+Div(n,n)+Mul(n))
                  + log(n+1)*MulMod(n)+Inv(n)),

loosely O((b+n)^2+n^4) with schoolbook integer operations. After setup, the
supplier reduces O(m) coefficients of at most H+LN bits, constructs two
inverse-companion star evaluations using O(m^2) modular operations, and
assembles four vectors in O(m) modular operations. A sufficient query bound
beyond integer setup and the selector is

    O(m*Div(H+LN+n,n) + m^2*(n+1)^2).

This describes the implemented companion routine, not general binary powering
or a dense multiplication table. Modular products have O(n)-bit operands and
O(n)-bit output, with constant-factor larger temporaries. No dense field,
ideal-factorization, trace, basis or general tensor multiplication engine is
constructed. The tests' separate generic multiplication pays its own costs.

Live arithmetic storage including table, setup, selectors, result vectors,
indices and inputs is bounded by

    O(N*(H+LN+1) + m*(n+1) + b+n+LN)

bits in the arithmetic model, plus integer-operation workspace, list/dict
object overhead, resident source/interpreter/imported module and runtime
allocator costs. The result alone carries 8m residues, m+1 signed F
coefficients, the echoed inputs and a constant-size selector witness, giving
O(m*(n+HF+1)+b+n+LN) bits of mathematical payload. q=1 still pays one
coordinate cell and one printed zero per entry. Ordinary dense/schoolbook
arithmetic fits the stated working-storage order; actual Python peak RSS and
allocator behavior are unmeasured. Object/pointer overhead adds O(N+m+t)
cells and is not silently counted as zero resident PROGRAM memory.

The CLI receives finite decimal strings of total length D, paying at least
their reading/storage cost and conversion cost (a loose schoolbook bound
O(D^2)). It loads the producer and selector code plus the Python standard
library/interpreter; the deployment must deliver these bytes and the chosen
runtime. It accepts no external mathematical evidence to parse. Each emitted
JSON integer pays decimal rendering, sign, separators and array/key framing;
output character length is O(m*(n+HF+1)+b+n+LN), with actual canonical integer
lengths in place of upper bounds when measured. Materialized `json.dumps`
and stdout encoding add full string/byte-buffer copies and their conversion
workspace. A loose quadratic conversion bound in total input/output bits is
sufficient; Python's concrete conversion algorithms are not certified here.
Loading a serialized result elsewhere pays reading, JSON parsing, integer
conversion, coefficient storage and any independent verification again.
Manual source evidence and proof/tests also cost their full delivered bytes;
they are not an executable source oracle. Repeated requests pay repeated
setup, loading where applicable, output and delivery.

All completed arithmetic is exact, with zero rounding or probabilistic error.
No floating-point approximation, residue-field-only evaluation, precision
truncation or physical clock is used. No minimum actual Parameters instance,
huge-N construction, latency guarantee, cost optimality, measured dominance,
polynomial-logN or binary-s efficiency is claimed.

## Independent bounded tests and scope

The bounded suites are `python3 -B test_cleared_alpha.py` and
`python3 -B test_quadratic_selector.py`. The cleared-alpha suite
uses a different cyclotomic construction: trial-factored Mobius exponents in
formal series, truncated at the independently counted totient. It obtains U
from extended Euclid over rational polynomials as N/G modulo Phi, rather
than using the production complement identity to produce expected U. It
checks the complement independently as a product of lower divisor polynomials.
Fixtures for N=1,2,3,4,6 fix signs and the leading Z factor explicitly.

For every tested prime power p^k dividing q, the oracle enumerates successive
digits of the quadratic root congruent to 0 mod p where p divides M, then
compares both branch images. It retains all m cyclotomic coefficients modulo
p^k, never evaluates Z only at residue-field roots. The branch map has unit
root difference and therefore distinguishes all quadratic coordinates; full
coefficient comparison retains all cyclotomic nilpotents. At primes not
dividing M it compares all 2m coordinates with the appropriate scalars,
covering ramified/nonreduced quadratic tails. Further tests use separate
convolution/reduction for AB=N, exponent reversal for full star, divisibility
refinement, q=1/N=1/M=1, denominator precision, API errors and real CLI calls.

The normal suite includes an oracle grid N=1..24,M=1..12 with eleven moduli,
explicit high powers and mixed tails, setup N=1..64 plus105 and210, and 768
refinement pairs. Its nine mutation children use memory-only modifications
to test wrong cyclotomic labels, omitted Z, unit-rescaled derivative, an
annihilator added to U, e/f reversal, radical-only q, failure to conjugate Z,
f=1-e on tails, and reversed coefficient blocks. Each child must fail the
same semantic probe with a named assertion failure, without a test error.
The parent reports each real child exit. The oracle algorithms differ from
production, but the tests and producer have the same author.

Finite execution validates only the tested cases. The all-input algebra and
source interpretation above are manual mathematics; no Lean/Reg verification,
import-closure audit, backend or axiom-closure report, kernel replay or frozen
declaration for this supplier accompanies them. The component supplies no
physical measurement or realization evidence.

The established classical RH reference is the global
`riemannHypothesis : RiemannHypothesis` in module `D5.S3.Zeros.GRH`.
No RH consequence or proof-method step is used here; this construction supplies
no verification of RH. Omega carriers, equalities and backend boundaries retain
their original meanings. Application to native or analytic consumers retains the
fixed-h, signed, occurrence/copy, full-history P7, each-own-mean P8, pending
length bias, actual age/residual, half-open seam, repeated-exposure and
paid-return conditions. The same configured Data, primeError, remainder and constants, one
universal row family with a common factor fixed before all queries, and coverage
of every prime/place/coprime twist and conjugate remain separate requirements.
Actual frame/argument and splitting-character suppliers, physical acquisition
and the complete native-to-arithmetic correspondence are not supplied by this
component. A reset, forced program, uniform choice among
the 64 occurrences, averaged kernel, global mean, truncation, postselection,
free access or replacement source is not justified by the finite quotient
construction.
