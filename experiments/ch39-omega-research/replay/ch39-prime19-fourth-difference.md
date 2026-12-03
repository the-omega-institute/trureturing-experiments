# Five bandwidth readings isolate the prime-19 cubic onset

The fourth difference of five equally spaced readings of the weighted $(16,17)$ minor cancels every additive polynomial of degree at most three in the weighted observable. Centering the five samples on the prime-19 contact $B_1$ with positive spacing $h$ gives the exact response $4\alpha h^3$, where $\alpha$ is the cubic coefficient of the weighted minor. A rational grid whose middle reading lies just below the contact has a separate positive interval certificate.

## The weighted Wilson signal

Use the angular half-bandwidth $B$ and the corrected matrix $M_{jm}=2\pi\sqrt m\,[P(H)+\mathcal A(H)-Z(H)]$ of the two original Wilson loops. Near the first contact the columns are $M_{16}=c\log 2$ and $M_{17}=c\log 17+\eta_1v$, with $\eta_1=\sqrt{17/19}\log 19\,W_B(B_1)$. The contact is $B_1=2(b-a)-\log(19/17)$. The source places the next contact at $B_2>2B_1$ and gives the outer spline as $W_B(\xi)=2(1-r)^3$ for $1/2\le r=|\xi|/B\le1$, with $W_B(\xi)=0$ outside the support. In particular, “The rank statements concern the exact analytic subtraction in (1) or (2).” The same-index linearization has additional corrections. [Corrected compact-band source, lines 29–103](https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-two-wilson-prime-bandwidth.md#L29-L103)

For $0<B\le\min(2B_1,B_2)$, linearity of the determinant in the second column gives
$$
Y(B):=B^3\det(M_{16},M_{17})=\alpha(B-B_1)_+^3,\qquad
\alpha=2\log 2\,\sqrt{17/19}\log 19\,\frac{s^2(4-7s)}{64}>0,\qquad
s=\frac{3822025}{12563572}.
$$
The determinant uses row order $12,15$ and column order $16,17$. Swapping either order flips the response. Each scalar entry of column 17 also fits the stencil, with its component of $2\sqrt{17/19}\log 19\,v$ as amplitude and the weighted Haar term as a cubic background.

The written explicit-formula argument identifies the model signal with the analytically corrected all-zero sum. Applying this stencil to a finite-prefix zero sum or an instrument readout requires error bounds for the five calibrated readings. The published finite cutoff certifies a minor at the single bandwidth $1/5000$. [Finite-cutoff source at the same commit](https://github.com/the-omega-institute/trureturing-experiments/blob/8b3f0ebe09d665fafe6e0cea43c0bf418d35c50b/experiments/ch39-omega-research/replay/ch39-two-wilson-finite-zero-cutoff.md#L1-L5)

## Exact five-point algebra

Let $S$ advance the sample index and use Omega's convention $D=I-S$. The exact fourth stencil is $y_0-4y_1+6y_2-4y_3+y_4$. The sign convention $S-I$ gives the same stencil at order four. Take bandwidth $x+jh$ at index $j=0,\ldots,4$. The ring identity allows arbitrary left endpoint $x$, amplitude $\alpha$ and spacing $h$. The increasing physical grid uses $h>0$ and five bandwidths in the stated spline interval.

- The fourth difference of a weighted background $p(B)=c_0+c_1B+c_2B^2+c_3B^3$ vanishes at every index. The Lean proof calls the pinned `annihilation_affine_pow`, extends the lower annihilating orders to four and uses linearity.
- With the contact exactly at the third reading, the five onset values are $0,0,0,\alpha h^3,8\alpha h^3$. The normalized offsets are $-2,-1,0,1,2$, and unit amplitude and spacing give exactly $4$. In physical units the response is $4\alpha h^3$.
- When the contact falls between the third and fourth readings, take $q=x+3h-B_1$. The five onset values are $0,0,0,\alpha q^3,\alpha(q+h)^3$. The Lean identity gives $\alpha[(q+h)^3-4q^3]$ and includes the centered grid at $q=h$.
- An additive background $U(B)$ on the unweighted minor enters the stencil as $B^3U(B)$. A constant $U$ gives a cubic. The Lean counterexample $U(B)=B$ on $1,2,3,4,5$ gives weighted fourth difference $24$.

The generic stencil, background and response identities have empty `#print axioms` lists. The normalized rational specialization and the uniform rational nonzero corollary each report only `propext` through Omega's rational ring laws. The linear raw-background counterexample has an empty list. [Pinned Omega source](https://github.com/the-omega-institute/omegamath/blob/cfa1d7f04be192a58e65c9730567c252be6cb830/src/OmegaMath/Algebra/FiniteDifferences.lean) · [Lean declarations](Ch39Prime19FourthDifference.lean)

## Rational grid and replay

The raw half-bandwidths are $(10,11,12,13,14)/100000$, with $h=1/100000$. The pinned rational bounds put the prime-19 contact strictly between the third and fourth readings and put the last reading below both $2B_1$ and the next contact. Fraction arithmetic verifies the interval for $q$ and the strict positivity of the stencil's cubic factor. At 192-bit precision Arb independently encloses $B_1$, then evaluates the original two columns and their weighted minor on all five readings. The fourth difference lies in $[19423,19424]/10^{21}$. [Reference output](ch39-prime19-fourth-difference.json)

With Lean 4.35.0 available through elan and Python with python-flint 0.9.0, run from the replay directory with a fresh scratch path.

    python3 -B replay-ch39-prime19-fourth-difference.py NEW_SCRATCH

The entry point rebuilds the required Omega modules from the pinned sources, compiles the Lean file with trust level zero and warnings fatal, and checks the printed axiom lists. It then performs the rational and Arb interval check using digest-checked inputs from the corrected source. It prints the machine-generated JSON to stdout and Lean's axiom audit to stderr. [Replay entry point](replay-ch39-prime19-fourth-difference.py)
