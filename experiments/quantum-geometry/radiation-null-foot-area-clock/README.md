# A periodic clock from the orbit area and the initial null feet

The periodic marked Einstein–Euler development admits a global relational time on a short future neighborhood of its initial slice. Subtract the average of the initial orbit areas at the two past null feet from the current orbit area. This gives a \(C^1\) function in the conformal orbit chart, with strictly timelike differential. Its levels form uniformly spacelike periodic slices and admit winding-one material labels with positive bounded lapse. The construction applies even when an advancing homogeneous spatial-volume clock fails at a material contact.

[Marked weak conformal development](https://github.com/the-omega-institute/trureturing-experiments/blob/eabe0a9eb7c6087934071e8b21eb6da5aaab7d0d/experiments/quantum-geometry/radiation-planar-marked-development/README.md) · [Initial positive null expansions](https://github.com/the-omega-institute/trureturing-experiments/pull/2806)

## Wave equation and initial anchoring

Write the metric in the conformal coordinates of the marked construction,
\[
 g=e^{2\alpha}(-dt^2+dx^2)+e^{2\beta}(e^{2\Gamma}dy^2+e^{-2\Gamma}dz^2).
\]
The longitudinal direction is periodic. Fix the two transverse Killing-coordinate periods; \(J=e^{2\beta}\) is the area of their orbit divided by the product of the periods. The physical fields are defined on a compact short-time cylinder with positive lower and finite upper bounds for \(e^{2\alpha}\), \(J\), the proper radiation density \(\rho\) and the material current density \(D\). The initial metric potentials are smooth in space, and the initial first metric derivatives are continuous, since the negative viscosity trace is Lipschitz.

The first-order metric equations imply
\[
  J_{tt}-J_{xx}=f,qquad f=\tfrac{2\kappa}{3}e^{2\alpha}\rho J.
\]
Indeed the equation for \(\beta\) is \(\beta_{tt}-\beta_{xx}=-2(\beta_t^2-\beta_x^2)+\kappa e^{2\alpha}\rho/3\). Apply the distributional product and chain rule to \(J=e^{2\beta}\), using the Lipschitz metric. Both terms quadratic in the first derivatives cancel. This also follows by mollifying the metric potentials and passing to their strong local first-derivative limits. In particular \(f\) is bounded and nonnegative. Write \(J_0(x)=J(0,x)\), \(K_0(x)=J_t(0,x)\). The strict positive initial null expansions give \(K_0>0\) throughout the circle, with \(m=\min K_0>0\). The scalar initial traces justify the periodic d'Alembert formula.

The current clock is
\[
 C(t,x)=J(t,x)-\tfrac12[J_0(x+t)+J_0(x-t)] .
\]
Intrinsically it is the area of the current orbit minus the average of the areas of the two orbits at the past null intersections with the initial surface. This definition depends on the specified initial surface and the transverse orbit normalization, and is unchanged by a change of conformal orbit coordinates or interchange of the two null directions. In the conformal chart the intersections are the lifted positions \(x\pm t\). For sufficiently small time they are the two local null feet in the periodic future of the initial slice.

The d'Alembert formula gives
\[
 C(t,x)=\tfrac12\int_{x-t}^{x+t} K_0(q)\,dq
       +\tfrac12\int_0^t\int_{x-(t-s)}^{x+(t-s)} f(s,q)\,dq\,ds .
\]
In particular \(C(0,x)=0\). Almost everywhere the null derivatives are
\[
 C_t\pm C_x=K_0(x\pm t)+\int_0^t f(s,x\pm(t-s))\,ds.
\]
They lie between \(m\) and \(M=\|K_0\|_\infty+T\|f\|_\infty\) on \(0\le t\le T\). This already gives strict positivity of \(C_t-|C_x|\) almost everywhere.

## Continuity of the null derivatives for the BV radiation solution

In the marked solution the acoustic state \(U=({\cal E},{\cal J})\) has bounded spatial variation uniformly on the time cylinder, and satisfies \(U_t+F(U)_x=S\) with \(F(U)=({\cal J},{\cal P})\), smooth on the compact physical range, and bounded source \(S\). Thus \(U\) is spacetime BV by the chain rule and the balance law. Its smooth primitive readout \(\rho\) is spacetime BV, and multiplication by the Lipschitz metric factors gives the same regularity for \(f\).

For either sign, fix any null line segment \(x\pm t=\lambda\). The absolutely continuous and Cantor parts of the derivative measure of \(U\) give zero mass to this line. At almost every point where a BV jump curve shares positive one-dimensional measure with the line, its jump normal agrees with the normal of the line up to sign. The balance law, whose source is bounded, then gives the Rankine–Hugoniot equality
\[
                    [U\pm F(U)]=0
\]
with the matching choice of sign. The maps \(U\pm F(U)\) are injective in the physical cone. In fact their first component is \(\rho(1\pm kv)/(1\mp v)\) and the ratio of the second component to the first is \((v\pm k)/(1\pm kv)\), where \(k=1/3\). The ratio identifies \(v\), and the first component then identifies \(\rho\). Thus the jump part of \(DU\) gives zero mass to every such segment as well. The BV decomposition and chain rule give zero mass to the segment for the derivative measure of \(f\). [Null stress variable identities](https://github.com/the-omega-institute/trureturing-experiments/blob/752b5c3ad8d10ef34e39689b528c4412096d967d/experiments/quantum-geometry/radiation-curved-volume-clock-obstruction/README.md) · [BV decomposition and traces](https://proceedings.centre-mersenne.org/item/10.5802/jedp.1.pdf)

For one sign put \(f_{\pm}(s,\lambda)=f(s,\lambda\mp s)\). Its distributional spatial derivative in \(\lambda\) is a finite measure, whose total variation assigns zero mass to every fiber \(\lambda=\lambda_0\). Let \(\mu_\pm\) denote the pushforward of this absolute derivative measure to the circle of \(\lambda\). It is finite and atomless. For
\[
 I_\pm(t,\lambda)=\int_0^t f_\pm(s,\lambda)\,ds
\]
the variation measure in \(\lambda\) is bounded by \(\mu_\pm\). This follows by testing the distributional derivative against one-dimensional tests and applying the BV slicing identity in \(\lambda\). It holds for each integration limit, since the slices at almost every \(s\) have integrable variation. A one-dimensional BV function with derivative measure bounded by a finite atomless measure has a continuous representative, with the oscillation on an interval bounded by the measure of its closure. The supremum of \(\mu_\pm(I)\) over intervals of length at most \(\eta\) tends to zero as \(\eta\downarrow0\), by compactness and atomlessness. This gives one common spatial modulus for all \(t\). Also \(\|I_\pm(t)-I_\pm(t')\|_\infty\le \|f\|_\infty |t-t'|\), first almost everywhere and then for the continuous representatives. Hence \(I_\pm\) is jointly continuous.

The null derivative formula for \(C\) now has continuous representatives. Since \(C\) is Lipschitz, its distributional first derivatives being continuous implies \(C\in C^1\), including the initial boundary from the right. The null bounds hold pointwise. The acoustic Rankine–Hugoniot relation on fixed null lines supplies the continuity of the integrated source even when the density has discontinuities.

## Periodic clock and material coordinates

Choose \(0<s<mT\). The strictly increasing function \(C(t,x)\) at each fixed \(x\) takes the value \(s\) at a unique time \(t=g(s,x)\). The implicit function theorem gives a \(C^1\) graph on the whole circle, with
\[
 \frac1M\le g_s=\frac1{C_t}\le\frac1m,qquad
 |g_x|=\left|\frac{C_x}{C_t}\right|\le1-\frac mM .
\]
Thus the graphs are uniformly spacelike in the conformal metric and tend uniformly to the original initial surface. Their positive lapse in \(s\) is
\[
 N=e^\alpha(C_t^2-C_x^2)^{-1/2},
\]
bounded above and below away from zero by the compact metric and null derivative bounds. All constants refer to a fixed finite initial slice.

The conserved material label \(Z(t,x)\) is the winding-one bi-Lipschitz coordinate with \(Z_x=D/D_0\) and \(Z_t=-vD/D_0\). Compose it with the clock chart, so
\[
  \partial_x Z(g(s,x),x)\big|_s=\frac D{D_0}(1-vg_x)>0
\]
almost everywhere in \((s,x)\), by the bi-Lipschitz substitution rule. The derivative has a uniform positive lower bound. By continuity the monotonicity and lower Lipschitz bound extend to every clock leaf. The winding-one increment and periodicity identify each leaf's material circle, and the spatial change of variables at fixed \(s\) preserves the lapse. Thus the material-coordinate chart is bi-Lipschitz and periodic. The material geometry and its induced volume density may be only almost-everywhere differentiable. The conformal graphs are \(C^1\).

The orbit area and initial reference surface determine the time function. The spatial volume may vary along each of its levels. It provides the periodic clock on the same weak spacetime whose advancing homogeneous-volume slicing can fail. The Hamiltonian reduction in this alternative clock requires a separate constraint analysis.

## Replay

The standard-library replay checks the pinned source digests, the slope and lapse bounds on rational inputs, and the continuity of a moving step-source integral along transverse null curves. The written BV argument establishes the result for actual weak radiation solutions.

~~~sh
python3 ch39-radiation-null-foot-area-clock.py
~~~

Use `--sources PATH` if the source experiments are outside the sibling directories.
