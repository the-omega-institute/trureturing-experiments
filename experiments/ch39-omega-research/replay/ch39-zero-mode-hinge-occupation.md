# Can the three chiral zero modes balance the Regge hinge loads?

**Written proof and exact finite replay.** In the fixed periodic \(3^4\) Wilson–overlap unit-flux model, the equal mixture of the three negative-chirality zero modes induces the grounded shell density \(P/3\). If a binary site mark routes the total occupation into the two hinge classes of Chapter 10.3, the closest occupation is \(19/30\) with or without \(C_3\) invariance. Every orthogonal projector with rational or CM-field coefficients misses exact balance, including projectors that act jointly on the spin, lattice and shell coordinates. [Replay](ch39-zero-mode-hinge-occupation.py) · [Complete census](ch39-zero-mode-hinge-occupation.json)

## The ensemble on the 18 grounded sites

The finite actual-zero readout retained \(11/1,17/1,19/1\) in the pinned arithmetic construction. The coordinate-cycle fixed lines of the three target bands have mutually orthogonal integer generators \(u_{11},u_{17},u_{19}\), with squared norms \(6,6,90\). They give
\[
P=\sum_{j\in\{11,17,19\}}\frac{u_j u_j^{\mathsf T}}{\|u_j\|^2}.
\]
The flux experiment uses scalar charge-one links with external flux integers \(k_{12}=k_{34}=1\) and Wilson mass \(M=2P-I\). The spin–lattice operator is the same along each line in \(\operatorname{im} P\) because the imposed links are scalar on the shell. In particular \(D=D_+\otimes P+D_-\otimes(I-P)\). The verified positive-mass block has one negative-chirality zero mode with unit representative \(\phi\), and the negative-mass block has no zero modes. Hence the joint zero-mode projector is \(\Pi_0=(|\phi\rangle\langle\phi|)\otimes P\). The equal mixture is \(\rho_0=\Pi_0/3\), and its partial trace over spin and lattice is \(P/3\). The scalar-link factorization and the equal ensemble are inputs to this comparison. [Arithmetic construction at c2391d0](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.md) · [Unit-flux proof at 62e30244](https://github.com/the-omega-institute/trureturing-experiments/blob/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.md)

For site \(i\), its weight in the ensemble is
\[
w_i=\frac{1}{3}\left(\frac{u_{11,i}^{\,2}}6+\frac{u_{17,i}^{\,2}}6+
           \frac{u_{19,i}^{\,2}}{90}\right)
     =\frac{15u_{11,i}^{\,2}+15u_{17,i}^{\,2}+u_{19,i}^{\,2}}{270}.
\]
The first two vectors have disjoint six-site supports, and their nonzero entries have square \(1\). On their union \(u_{19,i}=1\). On three of the other six sites \(u_{19,i}=-5\). On the remaining three \(u_{19,i}=1\). This gives 12 weights \(16/270\), three \(25/270\), and three \(1/270\). The corresponding diagonal entries of \(P\) are three times these weights. Each orbit below consists of the representative and its two coordinate cycles. [Pinned integer vectors and site order](https://github.com/the-omega-institute/trureturing-experiments/blob/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json)

| Orbit representative | Site weight | Orbit weight |
| --- | ---: | ---: |
| \((1,5,29)\) | \(16/270\) | \(48/270\) |
| \((1,29,5)\) | \(16/270\) | \(48/270\) |
| \((7,17,23)\) | \(16/270\) | \(48/270\) |
| \((7,23,17)\) | \(16/270\) | \(48/270\) |
| \((13,13,23)\) | \(25/270\) | \(75/270\) |
| \((11,11,25)\) | \(1/270\) | \(3/270\) |

## Total occupations and the signed hinge variation

Let \(A\) and \(B\) be the total loads on the 30 four-valent and 20 six-valent hinges, respectively, and put \(L_{\rm tot}=A+B>0\). The short squared-edge shift at the flat coordinate-chain cell has deficit derivatives \(3\) and \(-3\sqrt3\) in the respective classes. For a site mark \(S\) set \(q=\sum_{i\in S}w_i\), and assign \(A=L_{\rm tot}q,\ B=L_{\rm tot}(1-q)\). The derivative of the load-weighted curvature sum at flatness is \(3(A-\sqrt3 B)\). The deficits vanish there, so the terms from differentiating the loads vanish. Dividing the derivative by \(L_{\rm tot}\), with the overall \(1/(8\pi)\) omitted as in the chapter's stationarity calculation, gives
\[
F(q)=3[q-\sqrt3(1-q)]=3(1+\sqrt3)(q-p),\qquad
p=\frac{\sqrt3}{1+\sqrt3}=\frac{3-\sqrt3}{2}.
\]
Here \(q\) is the share of **total** load in the four-valent class. For a uniform assignment within each class the loads per hinge are \(L_{\rm tot}q/30\) and \(L_{\rm tot}(1-q)/20\). Their flat ratio is \(2/\sqrt3\), which is the ratio used for the chapter's per-hinge Born probabilities. For the normalized ensemble \(L_{\rm tot}=1\). Using the unnormalized trace over three zero modes gives \(L_{\rm tot}=3\) and triples the derivative. Including the Regge prefactor multiplies either derivative by \(1/(8\pi)\). [Book §10.3.1](https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/en/ch10-s03-finite-hinge-loads.md#sec-ch10-sqrt3-obstruction) · [Pinned flat-cell hinge replay](https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-regge-hinge-load.py)

## Complete binary counts and the optimum

For \(q=n/270\), the coefficient of \(t^k x^n\) counts marks of \(k\) sites. The unconstrained and \(C_3\)-invariant polynomials, respectively, are
\[
(1+tx^{16})^{12}(1+tx^{25})^3(1+tx)^3,\qquad
(1+t^3x^{48})^4(1+t^3x^{75})(1+t^3x^3).
\]
These formulas include the empty mark and the full mark. The replay enumerates every subset, cross-checks the coefficients by binomial expansion, and publishes the complete joint counts by \(k,n\) and the closest occupation at each feasible cardinality.

| Marks | Total subsets | Distinct occupations | Closest below \(p\) | Closest above \(p\) |
| --- | ---: | ---: | --- | --- |
| All | \(262{,}144\) | 168 | \(171/270\), 2,904 marks | \(172/270\), 3,432 marks |
| \(C_3\)-invariant | 64 | 20 | \(171/270\), 6 marks | \(174/270\), 6 marks |

In the 18-site census \(n=16a+25b+c\), with \(0\le a\le12\), \(0\le b,c\le3\). For \(n=171\) the triples \((a,b,c)=(6,3,0),(9,1,2)\) contribute \(924\) marks of size 9 and \(1{,}980\) of size 12. For \(n=172\) the triples are \((6,3,1),(9,1,3)\), giving \(2{,}772\) marks of size 10 and \(660\) of size 13. The orbit formula \(n=48a+75b+3c\) with \(0\le a\le4\), \(b,c\in\{0,1\}\) gives immediate neighbors \(171,174\). They choose two of the four middle-weight orbits and the heavy orbit, plus the light orbit for \(174\). One closest nine-site mark is the union of the orbits of \((1,5,29),(1,29,5),(13,13,23)\).

Squaring positive rational bounds gives \(467/270<\sqrt3<26/15\). Thus \(171/270<p<343/540\), and \(343/540\) is the midpoint of \(171/270\) and \(172/270\). The closest occupation in each class is \(q=19/30\), with \(A/B=19/11\). Its signed residual and force per unit total load are
\[
q-p=\frac{15\sqrt3-26}{30}\approx-0.000641262882228,\qquad
F(q)=\frac{19-11\sqrt3}{10}\approx-0.00525588832577.
\]

## Fixed projective measurements of any rank

Let \(E=E^*=E^2\). On the shell put \(Q=P,\ N=18\), and on the joint system put \(Q=\Pi_0,\ N=5832\). In either case \(q=\operatorname{Tr}(QE)/3\) and \(\operatorname{rank}Q=3\). For \(\operatorname{rank}E=r\) the trace of the positive contraction \(QEQ\) is at most \(\min(r,3)\). Applying this upper bound to \(I-E\) gives the lower bound
\[
\frac{\max(0,r-N+3)}3\ \le\ q\ \le\ \frac{\min(r,3)}3 .
\]
Since \(1/3<p<2/3\), the interval allows only \(2\le r\le N-2\). The following argument excludes exact equality at all ranks.

On the shell the rational matrix \(P\) is already defined over every coefficient field under consideration. In the joint system, the Hermitian Wilson kernel \(H\) has entries in the cyclotomic CM field \(K=\mathbb Q(\zeta_{36})\), since the link phases are ninth roots, the Pauli entries are Gaussian rational and \(P\) is rational. Write \(c\) for complex conjugation. Every embedding \(\sigma:K\hookrightarrow\mathbb C\) satisfies \(\sigma c=c\sigma\). The characteristic polynomial of \(H\) has real coefficients in \(K^+\), since \(H=H^*\). Each conjugate polynomial under an embedding of \(K^+\) is the characteristic polynomial of a Hermitian matrix, using an extension of that embedding to \(K\). Thus every eigenvalue of \(H\) is totally real. Adjoin the finitely many eigenvalues to \(K^+\) to obtain a totally real number field \(L\) with \(K\subset L(i)\).

The spectral projections of \(H\) are interpolation polynomials in \(H\) with coefficients in \(L\), using one interpolation node for each distinct eigenvalue. Their signed sum for the physical embedding is \(\operatorname{sgn}H\), so \(D=I+\Gamma\operatorname{sgn}H\) has entries in \(L(i)\). Choose a column basis \(X\) of \(\ker D\) by elimination over \(L(i)\). The orthogonal projector \(X(X^*X)^{-1}X^*\) equals \(\Pi_0\) and has entries in the same field. This argument uses the field of the Hermitian kernel and its spectral projections and works regardless of how an embedding permutes the eigenvalues.

Take \(E\) with coefficients in \(\mathbb Q\) or in any CM number field in the physical coordinate basis. Form the compositum with the CM field of \(Q\) (one may use \(\mathbb Q(i)\) for the shell). Every embedding of the compositum commutes with conjugation, since that identity holds on both generating fields. Under each embedding, \(E\) and \(Q\) remain orthogonal projectors and \(\operatorname{Tr}Q=3\). Consequently every conjugate of \(q=\operatorname{Tr}(QE)/3\) is in \([0,1]\). If \(q=p\), the compositum contains \(\sqrt3\). Its embedding sending \(\sqrt3\) to \(-\sqrt3\) extends to an embedding of the compositum into \(\mathbb C\). It takes \(p\) to \((3+\sqrt3)/2>1\), a contradiction. For rational shell measurements one can also see the obstruction directly, since \(\operatorname{Tr}(PE)/3\) is rational.

## Scope and replay

This is a finite Q2→Q4 obstruction for the stipulated occupation-to-total-load coupling, with a written field argument and an exact combinatorial certificate. The chiral multiplicity is inherited from the pinned finite overlap proof and its Arb certificate. The hinge deformation is independently specified. A common microscopic action would still have to select the gauge background and shell coupling, supply the zero-mode ensemble and the hinge assignment, and yield the required variations, continuum dynamics and gravity normalization. The \(C_3\) witness is an optimizer for this test class. All four common-action questions remain open. [Research map](../README.md#统一问题研究图谱)

Use Python 3.12 with assertions enabled. Download the two pinned JSON inputs alongside the script, then compare its output with the published census. The SHA-256 checks run before any arithmetic. The new replay uses the Python standard library. The linked source experiments document how to replay the input certificates and the Regge factors. [Shell JSON](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/c2391d0190a1906d4eb4cbf1a5e62872e6cff580/experiments/ch39-omega-research/replay/ch39-grounded-free-overlap.json) · [Unit-flux JSON](https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/62e30244895b3e3d5a04ec6eebbad3d065386436/experiments/ch39-omega-research/replay/ch39-grounded-overlap-unit-flux.json)

~~~sh
python3 -B ch39-zero-mode-hinge-occupation.py > replayed.json &&
diff -u ch39-zero-mode-hinge-occupation.json replayed.json
~~~
