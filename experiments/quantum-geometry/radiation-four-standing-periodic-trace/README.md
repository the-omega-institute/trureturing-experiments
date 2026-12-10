# Periodic exact ADM viscosity traces on the four-standing escape rays

For each sufficiently large amplitude on either orientation of either certified four-standing critical line, the exact planar marked ADM radiation constraint has a unique strictly negative periodic Lipschitz viscosity trace. Its magnitude is at least one in the dimensionless trace variable. It is inversion-even and has a downward corner in the momentum primitive at the minimum of the prescribed shape. The result uses the exact radiation constitutive law and includes profiles for which the differentiable inversion-even trace is excluded.

## The exact equation and actual ray geometry

Write the prescribed shape and momentum as \(u=aU\) and \(p=aP\) with amplitude \(a>0\), normalizing the unscaled first standing-wave amplitude to have absolute value one. Let \(X=X_c\) be the first four-standing critical value. With a half-period translation when necessary, take the minimum of \(U\) at \(\theta=0\). The coefficients of the certified first line obey
\[
  4|U_2|+9|U_3|+16|U_4|<974/1000 .
\]
Here \(U_n\) is the cosine coefficient of mode \(n\). Negation and half-period translation preserve this bound. The inequality \(|\sin(n\theta)|\le n\sin\theta\) on \([0,\pi]\) shows strict dominance of the first harmonic in \(U'\) on the open half-period. Taking the endpoint limits relative to \(\sin\theta\) also shows the two extrema are nondegenerate. The normalized shape is nonconstant and has zero average, so its unique minimum is negative. In this orientation \(U'>0\) on \((0,\pi)\) and \(U''(\pi)<0\). [Four-standing critical root and lines](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

Define the even periodic primitive \(r\), the curvature potential \(V\), the coefficient \(A\) and the unknown \(w\) by
\[
 r=p-\tfrac32\int_0^\theta p(s)u'(s)\,ds,\qquad
 V=p^2+Xe^{-2u}\left(\tfrac{21}{4}(u')^2-3u''\right),\qquad
 A=Xe^{-2u}/36,\qquad y=-\widehat T=r-w .
\]
The physical negative branch is \(y>0\), with
\[
 V+R(A(w')^2)-y^2=0,\qquad
 R(z)=12\ell-3\ell^{-2},\qquad z=\ell^2-\ell^{-1},\quad\ell\ge1 .
\]
Here \(R\) increases from \(R(0)=9\). Concavity of the square root gives \(\sqrt{\ell^2-\ell^{-1}}\le \ell-1/(2\ell^2)\), so \(R(z)\ge12\sqrt z\). In particular,
\[
 R(A(w')^2)\ge 2\sqrt X e^{-u}|w'| .
\]
The parity of \(p u'\) makes its period integral zero. Thus any periodic Lipschitz \(w\) also gives zero circulation of the exact planar material momentum. [Exact curved planar ADM reduction and comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

## A periodic supersolution through the negative potential

Set \(L=aU''(0)>0\), \(s=\sqrt L\theta\), \(B=\sqrt{XL}e^{-aU(0)}\), and \(E(s)=e^{-s^2/2}\). On bounded \(s\)-intervals, as \(a\to\infty\),
\[
 \frac{V(s/\sqrt L)}{B^2}\longrightarrow V_\infty(s)=E(s)^2(21s^2/4-3),\qquad
 e^{aU(0)-u(s/\sqrt L)}\longrightarrow E(s),\qquad
 \frac{r'(s/\sqrt L)}{B\sqrt L}\longrightarrow0 ,
\]
uniformly. Indeed \(u-u(0)\to s^2/2\), \(u'/\sqrt L\to s\), and \(u''/L\to1\) by Taylor expansion. The prescribed momentum and primitive derivatives have polynomial bounds in \(a\), whereas \(B\) grows exponentially.

On \(0\le s\le11/10\) put
\[
  Y(s)=\tfrac32 sE(s)+\varepsilon e^{3s},\qquad \varepsilon=10^{-4}.
\]
The first term solves the limiting signed-slope equality. Its positive correction gives
\[
  V_\infty(s)+2E(s)Y'(s)-Y(s)^2
     =\varepsilon e^{3s}\big(E(s)(6-3s)-\varepsilon e^{3s}\big)>0 .
\]
For instance \(E\ge79/200\), \(6-3s\ge27/10\) and \(e^{3s}<81\), so the bracket exceeds one. Take \(\bar y(\theta)=B Y(\sqrt L|\theta|)\) in this core. For positive \(\theta\) one has \(|(r-\bar y)'|\ge \bar y'-r'\); the lower bound is valid for either sign of \(Y'\). The limiting signed-slope inequality and uniform convergence give \(V+R(A((r-\bar y)')^2)-\bar y^2\ge0\) there for all sufficiently large \(a\). The negative side follows by reflection. At \(\theta=0\), \(r-\bar y\) has a downward corner because \(Y'(0)>0\) and \(r'(0)=0\). No smooth test touches from below there.

Between \(s=11/10\) and \(s=6/5\), take \(\bar y\) to interpolate linearly from \(B Y(11/10)\) to one. The following bounds show why the slope on this interval is immaterial:
\[
 \begin{split}
 V_\infty(11/10)-Y(11/10)^2
 &\ge \tfrac{63}{100}(79/200)^2
       -\tfrac{33}{10}(81/10000)-(81/10000)^2>7/100,\\
 V_\infty'(s)&=\tfrac{s}{2}e^{-s^2}(33-21s^2)>0
                        \quad(11/10\le s\le6/5).
 \end{split}
\]
The uniform potential expansion then gives \(V>\bar y^2\) over the taper and at both joins, for all sufficiently large \(a\). Every lower test slope is allowed there.

Outside the reflected taper, set \(\bar y=1\). Near the shape minimum, choose a fixed small neighborhood where \(U''>0\) and \((U')^2/U''\ge U''(0)\theta^2/2\), using the nondegenerate minimum. For \(|\theta|\ge(6/5)/\sqrt L\) in this neighborhood one has \(a(U')^2/U''\ge18/25>4/7\), so the curvature contribution to \(V\) is nonnegative. Near the maximum it is nonnegative because \(U''<0\). In the remaining compact region \(|U'|\) has a positive minimum and \(U''\) is bounded, so the quadratic term in \(a\) controls the curvature contribution there for sufficiently large \(a\). Hence \(V\ge0\) throughout the exterior, where \(V+R(A(w')^2)-1\ge8\).

The resulting \(\bar w=r-\bar y\) is an even periodic Lipschitz viscosity supersolution with \(\bar y\ge1\). All statements hold for sufficiently large \(a\) with the certified fixed shape. They use uniform asymptotics on the compact core and taper and do not assign a numerical amplitude threshold.

## Periodic solution and reflection

Extend the trace nonlinearity by \(G_1(y)=y^2\) for \(y\ge1\) and \(G_1(y)=2y-1\) otherwise. The periodic equation
\[
         V(\theta)+R(A(\theta)(w')^2)-G_1(r(\theta)-w)=0
\]
is coercive in the slope and strictly proper in \(w\) with constant two. For each fixed finite \(a\), the coefficients are smooth and \(A\) has a positive minimum. The constant functions sufficiently far below and above the range of \(r\) provide a subsolution and a supersolution, respectively, since \(G_1\) maps onto the whole real line. These constants work also for the periodic monotone grid in the curved planar construction. Its scalar updates converge between these barriers. The discrete equation gives a uniform Lipschitz bound at the fixed amplitude, and consistency and comparison give a periodic viscosity solution. These steps use only properness, the constant barriers and coercivity. [Periodic grid construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

Since \(\bar y\ge1\), the supersolution \(\bar w\) has the same residual in the extended equation. Comparison gives \(w\le\bar w\), hence \(y=r-w\ge1\). Thus the resulting solution satisfies the physical equation. Any two continuous strictly negative viscosity traces on the compact circle have a common positive lower bound on \(y\) and solve the same proper equation with an extension below that bound. Comparison gives uniqueness in this class, and reflection symmetry gives evenness.

At the minimum \(V(0)+9<0\) for all sufficiently large amplitudes, by the scaled limit at \(s=0\). The local classification therefore gives a downward corner in \(w\) with nonzero opposite one-sided derivatives. The local homogeneous-volume lapse still vanishes there. The periodic solution here is for the exact spatial trace constraint. A full time-dependent weak Einstein–radiation solution would require evolution and the remaining distributional field equations. [Local weak trace and lapse](https://github.com/the-omega-institute/trureturing-experiments/blob/6eac954e87377024386d1aba8e2e33e41fad3fa5/experiments/quantum-geometry/radiation-four-standing-weak-reflection/README.md)

## Replay

The standard-library verifier replays the certified root, checks the first-harmonic dominance and tests the rational core, taper and exterior comparison margins.

```sh
python3 ch39-radiation-four-standing-periodic-trace.py \
  --threshold ../radiation-four-standing-threshold/ch39-radiation-four-standing-threshold.py \
  --root-seed ../radiation-four-standing-threshold/root-seed.json \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-three-standing-critical-geometry/ch39-radiation-three-standing-critical-geometry.py
```
