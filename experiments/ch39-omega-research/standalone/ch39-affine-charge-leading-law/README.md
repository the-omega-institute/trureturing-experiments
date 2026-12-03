# An affine signed charge law fails joint gauge and Newton matching

On the fixed 19-site Behrend shell with the 49-point cubic, suppose the three heavy Dirac sectors have fixed complex normalizations \(c_X,c_E,c_C\) and share a positive mass unit that can vary on every draw. Assume all nine physical masses lie in \(1000\,\mathrm{GeV}<m<\sqrt{4\pi}\,v\) on each draw. Use the pinned one-loop heavy thresholds, coupled light running and central bare Regge term. If the mean bare inverse Newton coefficient is at most \(1.00000044\), exact mean gauge matching requires
\[
 \frac{|c_X|}{|c_C|}>e^{1.9476},\qquad
 \frac{|c_X|}{|c_E|}>e^{1.3527}.
\]
The charges \(q_X=-4,\ q_C=1,\ q_E=6\) are equally spaced. Every complex affine law \(c_j=p(q_j)\), \(p(q)=a+dq\), has \(c_X-2c_C+c_E=0\). Exact matching instead requires a normalized affine defect greater than \(0.4562268\). For an affine law at the same bare-mean cap, at least one of the three signed mean gauge residuals has absolute value greater than \(0.26109\) in \(2\pi\alpha^{-1}\) units. These are conditional written results with directed interval certificates. [Gauge and mass prescription][matching] · [Heat and Regge hypotheses][heat] · [Numerical certificate](certificate.json)

## Fixed operators and gauge projections

Write \(P(t)=t^3+\kappa_2t^2+\kappa_1t\) for the real monic cubic selected by the 49-point rule. At an actual positive Riemann zero ordinate \(\gamma\), the two clock angles are \(\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})\), where \(\theta_d=\arccos(1-d/1734)\). For each charge, \(A_q,B_q\) are the six-dimensional \(R=\omega\) compressions at opposite clock angles, in the pinned Berry and edge orientations. Let \(D_q=P(A_q)-P(B_q)\). The antiunitary reflection sends \(D_q\) to \(-D_q\). Its three positive eigenvalues \(\lambda_{j,k}\) give the unnormalized Dirac masses at draws with an admissible spectrum. The physical masses are
\[
 m_{j,k}=\mu\,|c_j|\,\lambda_{j,k},\qquad \mu>0 .
\]
The mass term on the three positive modes has singular values \(\mu |c_j|\lambda_{j,k}\), since its adjoint times itself is \(\mu^2 |c_j|^2\operatorname{diag}(\lambda_{j,k}^2)\). Thus each sector may have a fixed complex phase, and any phase in the common mass unit also drops out. The gauge and local heat prescriptions here use these positive masses and their squares. The mass window forces \(c_j\ne 0\) on every occupied sector. [Shell, cubic and antiunitary][selector] · [Dirac indices and matching convention][matching]

For the determinant formula, write \(U=[e_2,(A_q-B_q)e_2]\) with zero-based indexing, and let \(J\) exchange the two columns. The clock support gives \(A_q-B_q=UJU^\dagger\). Put \(K_M=[U,MU,M^2U]\). Telescoping the cubic gives
\[
 D_q=K_{A_q}
 \begin{pmatrix}
 \kappa_1J&\kappa_2J&J\\
 \kappa_2J&J&0\\
 J&0&0
 \end{pmatrix}
 K_{B_q}^\dagger .
\]
The middle matrix has determinant \(-1\). The rank-two difference gives \(K_{B_q}=K_{A_q}S\), with \(S\) block upper triangular and identity diagonal blocks. Hence \(\det D_q=-|\det K_{A_q}|^2\). Whenever this determinant is nonzero, opposite pairing gives \(\prod_{k=1}^3\lambda_{j,k}=|\det K_{A_q}|\). A common scalar shift of \(A_q\) in the Krylov columns preserves the determinant by triangular column operations. Write \(x,e,c\) for \(\tfrac13\log|\det K_{A_q}|\) in \(X,E,C\) order. [Pinned compression and selector][selector]

Let \(H\) be the gauge residual in GUT-normalized \(U(1),SU(2),SU(3)\) order, with sign high side plus heavy thresholds minus upward-evolved low side. Let \(\delta=Y^{\rm coupled}(v)-Y^{\rm one\,loop}(v)\), with \(Y_i=2\pi\alpha_i^{-1}\), and \(\epsilon=E_3(1-2/(4\gamma^2+1))\). At the pinned one-loop reference \(v(\gamma)\), define
\[
 L=(115,-333,218),\quad w=(5,3,-8),\quad
 r=-\log\epsilon-L\cdot\delta/804,\quad \sigma=w\cdot\delta/12 .
\]
Writing \(m_j\) for the geometric mean of the three physical masses in sector \(j\), summing the three Dirac thresholds per sector gives
\[
 \frac{L\cdot H}{804}=r-\log\!\left(\frac{m_X m_E^{23/67}}{m_C^{90/67}}\right),
 \qquad \frac{w\cdot H}{12}=\log(m_C/m_E)-\sigma .
\]
For \(A\in\{0,1\}\), put \(t=A+23/67\), \(Q_A=L/804-tw/12\), \(T_A=r+t\sigma\) and \(f_A=x-Ae-(1-A)c\). The projection is
\[
 D_A=Q_A\cdot H=T_A-f'_A,\qquad
 f'_A=\log\!\left(\frac{m_X}{m_E^A m_C^{1-A}}\right)=f_A+h_A,\qquad
 h_A=\log\!\left(\frac{|c_X|}{|c_E|^A|c_C|^{1-A}}\right).
\]
The common unit cancels on each draw. The correction \(h_A\) is constant because the sector coefficients are independent of the draw. [Two absolute gauge projections][matching] · [Earlier signed mean projection][signed-mean]

## All-height bounds

Let \(b=M_{\rm bare}^2/M_P^2\) and \(b_*=1.00000044\). The central normalization is
\[
 b(\gamma)=\frac{4\pi}{3\sqrt{5}}
   \left(\frac{v}{M_Pg_{\rm low}}\right)^2
   \left(\gamma^2+\frac{1823}{60}\right).
\]
Use \(M_P=1.22089\times 10^{19}\,\mathrm{GeV}\), \(g_{10}/g_5=1\) and \(g_i(1\,\mathrm{TeV})=(0.467453,0.63811,1.0583)\). In the prescribed local heat model, measured Newton normalization and a nonnegative local vacuum coefficient imply \(\mathbb E b<b_*\) when the bare volume term and classical vacuum constant are zero. This implication uses the pinned field census and common positive proper-time cutoff on each draw, with nonnegative mass squares. The proof below uses \(\mathbb E b\le b_*\) directly. [Bare Regge normalization][regge] · [Local heat bound][heat]

Up through height \(40000\), the checker regenerates the \(2^{-44}\) dyadic height boxes for all 49,395 positive zeros, supplies exact full-strip counts at block separators and at the cutoff, and hashes the regenerated data. For each box it computes all three shifted six-column Krylov determinants with Arb, certifies that they are nonzero, and checks \(T_A-f_A+s_A(b-b_*)>M_A\) for both rows below. The matching inputs, including \(\sigma\), come from the same pinned interval light flow.

| \(A\) | \(s_A\) | \(M_A\) | Enclosure of the finite minimum | Ordinal with lowest interval lower endpoint |
| --- | ---: | ---: | ---: | ---: |
| 0, \(X/C\) | \(0.77\) | \(1.9476\) | \([1.94771125,1.94776790]\) | 4,847 |
| 1, \(X/E\) | \(1.3\) | \(1.3527\) | \([1.35284201,1.35293736]\) | 18,139 |

For \(\gamma\ge40000\) the physical mass window gives \(f'_A<\log(\sqrt{4\pi}\,v/(1000\,\mathrm{GeV}))\) on the corrected spectrum. The certified monotonic chord response encloses \(\epsilon\) between its value at \(40000\) and \(E_3(1)\). Evaluating the reference on this interval encloses \(T_A\), the mass bound and the positive coefficient of \(\gamma^2+1823/60\) in \(b\). Replacing \(\gamma^2\) by \(40000^2\) gives uniform lower bounds \(D_0+s_0(b-b_*)>2.09977011\) and \(D_1+s_1(b-b_*)>15.34754090\). The tail bounds are independent of the phases and hold for every higher ordinate in the full strip. [Replay](replay.py) · [Certificate](certificate.json) · [Source zero checker][zeros]

## Matching and the affine defect

Use the same probability law for the gauge and bare gravitational coefficients. A distribution on the actual ordinates, with any additional draw-dependent common mass units and cutoff values allowed by the hypotheses, suffices. The physical window and the uniformly bounded gauge reference make \(D_A\) integrable, and the finite bare mean makes \(s_A(b-b_*)\) integrable. If \(h_A\le M_A\), the finite inequality gives \(D_A+s_A(b-b_*)>0\) on every finite draw, and the tail inequality gives the same strict sign on every other draw. Hence \(\mathbb E D_A>0\). If the three mean gauge residuals vanish, this argument forces \(h_0>M_0\) and \(h_1>M_1\).

The reverse triangle inequality yields the defect bound for any complex coefficients that match the targets,
\[
 \frac{|c_X-2c_C+c_E|}{|c_X|}
 \ \ge\ 1-2\frac{|c_C|}{|c_X|}-\frac{|c_E|}{|c_X|}
 \ >\ 1-2e^{-1.9476}-e^{-1.3527}
 \ >\ 0.4562268 .
\]
The first inequality can be saturated at fixed magnitudes by aligning \(c_C\) with \(c_X\) and taking \(c_E\) in the opposite direction, whenever the right-hand side is positive. The obstruction includes complex coefficients with arbitrary fixed relative phases, real coefficients of either sign, and probability concentrated on a single ordinate. In the exact matching argument the necessary magnitude ratios alone already exclude every relative phase satisfying the affine identity.

There is also a quantitative obstruction without assuming exact mean gauge matching. Put \(S=2e^{-M_0}+e^{-M_1}\) and \(\Delta=-\log S\). The affine identity implies \(1\le 2e^{-h_0}+e^{-h_1}\), so at least one \(A\) has \(h_A\le M_A-\Delta\). With that same \(A\) on every draw, the finite interval bound gives \(D_A+s_A(b-b_*)>\Delta\), and the tail bounds give this inequality there too. Thus \(\mathbb E D_A>\Delta>0.6092\). Since \(\|Q_0\|_1=1\) and \(\|Q_1\|_1=7/3\), one gets \(\max_i|\mathbb E H_i|>(3/7)\Delta>0.26109\). [Certified numerical bounds](certificate.json)

## Scope for Chapter 39

For Q1 and Q4, the bound excludes the fixed affine normalization as a simultaneous explanation of the gauge targets and the specified Newton and vacuum conditions. The argument allows unequal, fixed sector magnitudes to test exact matching and quantifies the deviation from an affine law that the targets force. A common microscopic action still needs to select the heavy operator and mass unit, derive scheme-consistent heavy and mixed higher-order matching and the Higgs scale, and derive the curved background equations, absolute positive vacuum term and Lorentzian helicity-two propagation. Q2 still needs the interacting Weyl operator, its measure, mirror exclusion and a dynamical selection of three light families. Q3 still needs light charged and neutral flavor predictions and a microscopic proton-decay coefficient or exact selection rule. Complete same-action solutions to the four original questions stand at \(0/4\). [Original four questions][questions]

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The checker fetches inputs at immutable public commits and verifies each SHA-256 digest before use. It runs the pinned source zero generator in-process, checks the stream digest, computes the two finite projections and encloses both analytic tail bounds. Optional offline inputs go under `--pins DIRECTORY` at `<commit>/<path relative to experiments/ch39-omega-research>`. The certificate reports outward integer endpoints in the units indicated by the keys.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[selector]: https://github.com/the-omega-institute/trureturing-experiments/tree/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector
[matching]: https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses
[regge]: https://github.com/the-omega-institute/trureturing-experiments/tree/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros
[heat]: https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge
[signed-mean]: https://github.com/the-omega-institute/trureturing-experiments/tree/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates/zeros.py
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/922710c051722190bc2a6c31150f900aed569464/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#L585-L591
