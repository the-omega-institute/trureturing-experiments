# Uniform massless limit of the massive soft TT coefficient

For a finite signed family of conserved future timelike momenta, the squared leading soft TT profile has a Lorentz-invariant angular coefficient. After signed conservation cancels the mass logarithms, a bound of \((\sum_i m_i)^2/(64\pi^2)\) controls the difference from the logarithmic pair sum evaluated at the same invariants. This gives the massless limit even with unequal mass decay rates and collinear limiting momenta. The pair factor is Weinberg's massive infrared angular factor in the source-norm normalization used here. [Research issue #1468](https://github.com/the-omega-institute/trureturing-experiments/issues/1468) · [Weinberg, *Infrared Photons and Gravitons*](https://doi.org/10.1103/PhysRev.140.B516)

## TT normalization and invariant pair integral

Take metric \((-+++)\), future timelike \(p_i\) with \(p_i^2=-m_i^2\) and \(m_i>0\), and signs \(\eta_i=\pm1\) satisfying \(\sum_i\eta_i p_i=0\). Write \(\ell=(1,n)\) for unit \(n\in S^2\), and use
\[
 J^{\mu\nu}(\ell)=\sum_i\eta_i\frac{p_i^\mu p_i^\nu}{-p_i\cdot\ell},\qquad
 A(n)=\frac{1}{2\sqrt2}\operatorname{TT}_n J_{\rm spatial}(\ell),\qquad
 W=\int_{S^2}\|A(n)\|_{\rm F}^2\frac{d\Omega}{(2\pi)^3}.
\]
This is the continuum convention inherited from the massless additive experiment. Conservation gives \(\ell_\mu J^{\mu\nu}=0\). Rotate \(n\) to \(e_z\). Then \(J^{3\nu}=J^{0\nu}\), and symmetry makes every time and longitudinal term cancel in the invariant trace and contraction. What remains is the trace and squared norm on the two transverse axes. TT subtraction in that plane gives
\[
 \|\operatorname{TT}_n J_{\rm spatial}\|_{\rm F}^2
 =J:J-\tfrac12(\operatorname{tr}_\eta J)^2.
\]
The factor \(1/8\) from \(A\) and \(4\pi/(2\pi)^3\) from the normalized spherical average give \(1/(16\pi^2)\). Write \(s_{ij}=-p_i\cdot p_j\) and \(a_{ij}=m_i m_j\). Expanding the invariant quadratic gives
\[
 W=\frac{1}{16\pi^2}\sum_{i,j}\eta_i\eta_j K(s_{ij},a_{ij}),
 \qquad K(s,a)=(s^2-a^2/2)I_{ij},
 \qquad
 I_{ij}=\left\langle\frac{1}{(-p_i\cdot\ell)(-p_j\cdot\ell)}\right\rangle_{S^2}.
\]
The sum is over ordered pairs. [Massless additive normalization #1463](https://github.com/the-omega-institute/trureturing-experiments/issues/1463)

For a future timelike vector \(P\), integrating over the polar cosine around \(\mathbf P\) gives
\[
 \left\langle (-P\cdot\ell)^{-2}\right\rangle_{S^2}
 =\frac{1}{(P^0)^2-|\mathbf P|^2}.
\]
Apply \(1/(BC)=\int_0^1[xB+(1-x)C]^{-2}dx\) and set \(t=x/(1-x)\). For \(s=s_{ij}\) and \(a=a_{ij}\) this gives
\[
 I_{ij}=\int_0^\infty\frac{dt}{m_i^2t^2+2st+m_j^2}
 =\frac{\operatorname{arcosh}(s/a)}{\sqrt{s^2-a^2}}\qquad(s>a).
\]
Indeed, with \(D=\sqrt{s^2-a^2}\) the integral is \(\log((s+D)/(s-D))/(2D)\). At \(s=a\), the denominator is \((m_it+m_j)^2\), and the exact value is \(1/a\). In particular any coincident-four-velocity pair has \(K(a,a)=a/2\), and a diagonal term contributes \(m_i^2/2\) to the ordered sum. The invariant form of each pair makes \(W\) unchanged by a simultaneous Lorentz transformation.

## Uniform pair error and massless limit

Put \(\beta=\sqrt{1-(a/s)^2}\in[0,1)\). With the removable value at \(\beta=0\), subtract the logarithmic term as follows.
\[
 \frac{K(s,a)}{s}-\log(2s/a)
 =\frac{1+\beta^2}{2\beta}\operatorname{artanh}\beta
       -\log\frac{2}{\sqrt{1-\beta^2}}
 =\frac12-\log2+\sum_{n\ge1}\frac{\beta^{2n}}{2n(4n^2-1)}.
\]
The expression tends to zero as \(\beta\uparrow1\). This follows directly from \(\operatorname{artanh}\beta-\log(2/\sqrt{1-\beta^2})=\log((1+\beta)/2)\) and \((1+\beta^2)/(2\beta)-1=(1-\beta)^2/(2\beta)\). The power series converges at one. Thus the negative of the remainder equals
\[
 \sum_{n\ge1}\frac{1-\beta^{2n}}{2n(4n^2-1)}
 \ \le\ (1-\beta^2)\sum_{n\ge1}\frac1{2(4n^2-1)}
 =\frac{1-\beta^2}{4}.
\]
The inequality is \(1-\beta^{2n}\le n(1-\beta^2)\). The exact finite first moment is \(\frac14(1-(2N+1)^{-1})\) through \(n=N\), by telescoping. Multiplying by \(s\) gives the full pair bound
\[
 0\le s\log(2s/a)-K(s,a)\le \frac{a^2}{4s}\le \frac a4,
\]
including \(s=a\).

Exact conservation implies \(\sum_j\eta_j s_{ij}=0\) for each \(i\). Therefore the separable terms \(\log m_i+\log m_j\) and any common log scale cancel in the signed logarithmic sum. With any \(\mu>0\) define
\[
 W_{\log}=\frac1{16\pi^2}\sum_{i,j}\eta_i\eta_j s_{ij}\log(s_{ij}/\mu^2).
\]
Taking the triangle inequality after the exact log cancellation gives
\[
 |W-W_{\log}|\le \frac{(\sum_i m_i)^2}{64\pi^2}.
\]
For a finite convergent conserved family with all masses tending to zero, the bound tends to zero regardless of relative rates. The limiting \(s_{ij}\) can vanish for collinear legs, and \(s\log(s/\mu^2)\) extends continuously to zero with value zero. The result is the invariant massless formula for the limiting momenta. [Massless pair sum #1463](https://github.com/the-omega-institute/trureturing-experiments/issues/1463)

## Mass-three right-angle center-of-momentum fixture

Take \((5,\pm4,0,0)\to(5,0,\pm4,0)\) with two plus and two minus signs. The ordered invariant table is
\[
 (s_{ij})=
 \begin{pmatrix}
 9&41&25&25\\41&9&25&25\\25&25&9&41\\25&25&41&9
 \end{pmatrix}.
\]
The self and opposite-beam entries contribute with a plus sign and the crossed entries with a minus sign. Their multiplicities are four, four and eight, respectively. With \(a=9\) this yields
\[
 16\pi^2 W=18+\frac{3281}{20}\log 9
 -\frac{1169}{\sqrt{34}}\log\!\left(\frac{25+4\sqrt{34}}9\right).
\]
At \(n=e_z\), the squared profile is \(256/25\). The rational boost with \(\beta=3/5\), \(\gamma=5/4\) along \(x\) takes the four momenta to
\[
 (37/4,35/4,0,0),\quad (13/4,-5/4,0,0),\quad
 (25/4,15/4,4,0),\quad (25/4,15/4,-4,0).
\]
The replay checks the invariant table and conservation exactly in both frames, then directly integrates the TT tensors over the sphere in each frame on a \(192\times384\) midpoint grid. Both numerical values agree with the invariant formula within \(3\times10^{-6}\). It checks the pair bound for unequal masses at common four-velocity and for timelike pairs approaching the same null direction at unequal rates. A conserved unequal-mass family also checks the summed bound. The computation concerns prescribed additive continuum profiles. [Angular normalization #1457](https://github.com/the-omega-institute/trureturing-experiments/issues/1457)

~~~sh
python3 ch39-staggered-massive-soft.py
~~~
