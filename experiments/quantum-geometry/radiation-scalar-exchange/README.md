# Scalar source exchange in the flat paired subtraction model

Use the conformally coupled massless field and the repeated-mass pairs of the flat subtraction model. Set \(j(s)=\sqrt{(1-B/s)_+}\), \(k(s)=\sqrt{(1-2B/s)_+}\), \(U(s)=384\pi^2\rho_{\rm S}(s)=2B(s-B)(j-k)+2B^2k\) for \(s\ge B>0\), with \(U=0\) below \(B\). It is continuous, strictly positive above \(B\), and tends to \(3B^2\) at infinity. In particular \(g(s)=U(s)/s^2\) is integrable, and \(g(B+\delta)\sim 2B^{-3/2}\delta^{3/2}\). The weighted density \(g\) vanishes at the threshold. [Paired mass subtraction](https://github.com/the-omega-institute/trureturing-experiments/blob/160439b307e0d0312dad86d3515bb1e48a508849/experiments/quantum-geometry/radiation-cross-channel-subtraction/README.md)

Keeping the AMM scalar projector convention in Eqs. (2.1) and (2.18), write the Einstein-subtracted scalar exchange between conserved sources. Ignoring the common gravitational factor, its coefficient multiplying the scalar source bilinear \(\operatorname{tr}J_1\operatorname{tr}J_2/3\) is \(A(z)=1/z-1/(zQ(z))\), where
\[
 L(z)=\int_B^\infty g(s)/(z+s)\,ds,\quad Q(z)=1+\gamma zL(z),\quad A(z)=\gamma L(z)/Q(z),\qquad
 \gamma=5\lambda/4,\quad \lambda=16\pi G_{\rm N}\epsilon b_0 .
\]
The scalar local coefficient is fixed to make the sum of local and nonlocal scalar form factors tend to zero at high positive \(z\). In AMM this is \(\beta_R+F_{\rm S}(z)/12=-L(z)/(4608\pi^2)\) before multiplication by \(\epsilon\). Moving the resulting stress to the left of the original scalar equation gives the sign in \(Q\). Here the observable is the change in scalar exchange between conserved sources. [AMM Eqs. (2.1), (2.14c) and (2.18a,c)](https://arxiv.org/pdf/0907.0823#page=14)

For \({\rm Im}\,z\ne0\), \({\rm Im}\,Q=\gamma\,{\rm Im}\,z\int_B^\infty s g(s)/|z+s|^2\,ds\). Thus no nonreal zero. For real \(z>-B\), \(Q'>0\), \(Q(0)=1\), and \(Q(-B)=1-\gamma B(4-\pi)\). The latter follows by putting \(x=B/s\) and integrating \(2\int_0^1[(j-k)+x k/(1-x)]\,dx\), with \(j=\sqrt{1-x}\), \(k=\sqrt{(1-2x)_+}\). On the cut interior \(\operatorname{Im}Q(-s+i0)=\gamma\pi s g(s)>0\). Hence there is exactly one mass atom in the gap if \(\gamma B(4-\pi)>1\), at \(z=-s_*\in(-B,0)\); its residue is \(1/(s_*Q'(-s_*))>0\). For strict inequality in the other direction there is no atom, and at equality the atom sits at the endpoint. In the tensor positive-mass regime \(\lambda B\le1/(5\log2)\), the scalar gap condition is strictly subcritical.

At equality the derivative \(Q'(-B)=\gamma(3\pi-6)\) is finite. Indeed \(J=\int_B^\infty U(s)/[s(s-B)^2]\,ds\) becomes \(2\int_0^1[(j-k)/(1-x)+xk/(1-x)^2]\,dx\) under \(x=B/s\). The \(j\) term contributes \(4\); the total of the other two terms is \(-10+3\pi\), by \(y=\sqrt{1-2x}\) and integration of \(y^4/(1+y^2)^2\). Thus the endpoint residue is \(r_*=(4-\pi)/(3\pi-6)\). To justify an atom at the branch endpoint, use the exact difference
\[
 Q(-B+\delta)-Q(-B)-\delta Q'(-B)
 =-\gamma\delta^2\int_0^\infty
    (B+v) g(B+v)/[v^2(\delta+v)]\,dv .
\]
The leading density of the integrand before \((\delta+v)^{-1}\) is a constant times \(v^{-1/2}\); its transform grows as \(\delta^{-1/2}\) uniformly on both sides of the slit. Subtract this leading term with fixed compact cutoff; the near-threshold remainder is \(O(v^{1/2})\) and its transform is bounded uniformly. This follows by subtracting its value at \(v=\operatorname{Re}(-\delta)\) on a centered interval of width comparable to \(v\), and using local derivative bounds. The positive-distance part is bounded directly. Therefore the full remainder in Q is \(O(|\delta|^{3/2})\) and \(A-r_*/\delta=O(|\delta|^{-1/2})\). The subtracted endpoint circle contributes zero. The continuum density is \(\gamma g(s)/|Q(-s+i0)|^2\), asymptotic to \(2\gamma(s-B)^{-1/2}/[B^{3/2}Q'(-B)^2]\) at equality. It is positive and integrable.

Finally \(S_0=\int_B^\infty g(s)\,ds=2B\log 2\), by the substitution above and \(\int_0^1(j-k)/x\,dx=\log2\). At large complex z the transform obeys \(zL(z)=S_0+O(\log|z|/|z|)\) uniformly to the cut. Use \(s g(s)=3B^2/(s+B)+O(s^{-2})\), zero extension below B, and the same subtraction estimate as for the tensor transform. Hence \(A(z)=O(1/|z|)\), and the Cauchy contour gives its exact representation by a nonnegative continuum plus the atom when present, with total mass \(\gamma S_0/(1+\gamma S_0)\). The scalar correction is analytic at \(z=0\). In the range \(\lambda B\le 1/(5\log 2)\), the flat regulated exchange between conserved sources consists of the Einstein exchange and positive spin-two and spin-zero continua, with no additional atom in either channel. Both additions have zero local contact. A trace-curvature measurement would introduce another factor of \(z\) in the scalar correction. This calculation fixes the two flat exchange channels. The full stress variation and stability of the regulated FLRW equation remain open. [Mass-dependent tensor inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/5b214063e8a6a04048b07144ca57b0135a1040d1/experiments/quantum-geometry/radiation-mass-dependent-cutoff/README.md)


## A scalar pole for thin stencils that cancel six vacuum orders

Use the six-order construction with base thresholds \((1,2,3)\) and common base coupling \(23/100\). Its scalar cut is nonnegative and the three paired stencils have centers \(x_i(\delta)=1/z_i(\delta)\), common half-width \(\delta>0\), and strengths \(D_i=w_i(\delta)x_i(\delta)^3/\delta^2\). The symbols \(x_i,w_i\) without a width argument below denote their positive limits at zero width. The three limiting inverse scale nodes lie in \((48,49)/1000,(775,776)/1000,(1413,1414)/1000\). Write \(x_*,w_*\) for the center and weight of the largest inverse scale node. Thus \(x_*<1\) and it is strictly smaller than the other centers. This choice of state and matter coefficients uses the translated vacuum experiment. [Six-order cancellation](https://github.com/the-omega-institute/trureturing-experiments/blob/d26dde4e98d75aef73fa79b3ade855367103fb23/experiments/quantum-geometry/radiation-out-vacuum/README.md#translated-stencils-cancel-six-orders)

Let \(g_\delta=U_\delta/s^2\) be the combined flat scalar spectral weight and \(\tau_\delta=x_*(\delta)-\delta\) its first threshold for small \(\delta\). Use the same high-energy contact convention and scalar form \(Q_\delta=1+\gamma z\int g_\delta(s)/(s+z)\,ds\) as above. Then
\[
 J_\delta=\tau_\delta\int_{\tau_\delta}^\infty
                  \frac{g_\delta(s)}{s-\tau_\delta}\,ds
   \sim \pi(2\sqrt2-2)\,w_* x_*^{5/2}\,\delta^{-1/2}.
\]
In particular, any fixed \(\gamma>0\) gives a unique positive-mass scalar atom in the open gap for all sufficiently small widths. Its residue is positive. The tensor weight remains that of the initial gapped triple, so its usual positive-measure range remains available at the same time.

### Edge estimate and the narrow-width limit

For a single stencil the added scalar weight is \(D_i\) times the second difference of \((1-x/s)_+^{3/2}\). At the first threshold, set \(s=\tau_\delta+\delta y\) and
\[
 F(y)=y^{3/2}-2(y-1)_+^{3/2}+(y-2)_+^{3/2}.
\]
The first stencil contributes
\[
 \tau_\delta D_*(\delta)\delta^{3/2}
       \int_0^\infty\frac{F(y)}{y(\tau_\delta+\delta y)^{3/2}}\,dy
\]
to \(J_\delta\). The ratio \(F(y)/y\) is \(O(y^{1/2})\) at zero and \(O(y^{-3/2})\) at infinity. The denominator is uniformly bounded below for small widths. Dominated convergence applies after multiplication by \(\sqrt\delta\). Two integrations give
\[
 F(y)=\frac34\int_{[0,1]^2}
       \frac{\mathbf 1_{a+b<y}}{\sqrt{y-a-b}}\,da\,db,\qquad
 \int_0^\infty \frac{F(y)}y\,dy
   =\frac{3\pi}{4}\int_{[0,1]^2}\frac{da\,db}{\sqrt{a+b}}
   =\pi(2\sqrt2-2).
\]
The positive integrand permits interchanging the integrals. The factor \(w_* x_*^{5/2}\) follows from the chosen \(D_*\) and the limit \(\tau_\delta\to x_*\).

The other terms have thresholds bounded away from \(\tau_\delta\) and contribute \(O(1)\). For a uniform integral bound on each stencil, use the second-difference formula as a tent average of
\[
 K_r(s)=\frac{3\,\mathbf 1_{s>r}}{4s^{3/2}\sqrt{s-r}}.
\]
Indeed \(\int_0^\infty K_r(s)\,ds=3/(2r)\) for \(r>0\), and the total mass of the tent is \(\delta^2\), while \(D_i\delta^2\) stays finite. The kernels \(K_r\) vary continuously in \(L^1(ds)\) for \(r>0\), by translation and dilation of the integrable kernel \(K_1\). It follows that \(g_\delta\) converges in \(L^1\) to
\[
 g_\infty(s)=g_{\rm base}(s)+\sum_i w_i x_i^3 K_{x_i}(s).
\]
In particular \(L_\delta(z)=\int g_\delta(s)/(z+s)\,ds\) and its first derivative converge uniformly on each compact real subinterval of \((-x_*,0]\).

### The pole and its limit

For each fixed width \(Q_\delta(-\tau_\delta)=1-\gamma J_\delta\), \(Q_\delta(0)=1\), and \(Q_\delta'(z)>0\) throughout the gap. Hence a negative edge value gives exactly one open-gap zero at \(z=-\sigma_\delta\) with \(0<\sigma_\delta<\tau_\delta\). The residue in the Einstein-subtracted scalar exchange is \(1/[\sigma_\delta Q_\delta'(-\sigma_\delta)]>0\). The strict boundary imaginary part above the cut and the absence of nonreal zeros follow from the positive cut, as above. The scalar cut is strictly positive for \(s>\tau_\delta\) because the first stencil's second difference is positive there.

The limiting scalar form factor has its own unique simple gap zero. Its left boundary value tends to \(-\infty\), since \(g_\infty\) grows like a positive multiple of \((s-x_*)^{-1/2}\) immediately above the first threshold. Monotonicity and the compact convergence yield convergence of the widths' pole masses and residues to the limiting positive values. The tensor cutoff of the base triple has
\[
 \int_0^\infty w_{\rm T}(s)\,ds
  =\frac52\int_{[0,1]^2}\frac{da\,db}{1+a+b}
  =\frac52(3\log3-4\log2).
\]
The tensor formula has no additional gap zero for positive \(\lambda\) with \(\lambda\int w_{\rm T}\le1\). In the gap to its first cut, the tensor denominator is greater than or equal to one at nonpositive \(z\). The conclusion uses the flat exchange conventions and the specified field list. The retarded stress variation on a common curved background remains open. [Tensor dispersive inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/5b214063e8a6a04048b07144ca57b0135a1040d1/experiments/quantum-geometry/radiation-mass-dependent-cutoff/README.md)

## Scalar threshold when the loop coupling and width vanish together

Use the same translated stencils and write \(C=w_*x_*^{5/2}>0\). Let the scalar coupling vary with width so that \(\gamma_\delta/\sqrt\delta\to k\in(0,\infty)\). Define
\[
 h(b)=\pi[(b+2)^{3/2}-2(b+1)^{3/2}+b^{3/2}],
 \qquad k_c=\frac1{C h(0)} .
\]
For \(k<k_c\) there is no open-gap pole at small width. For \(k>k_c\) there is one. If \(z=-\sigma_\delta\) is that pole, then
\[
 \frac{\tau_\delta-\sigma_\delta}{\delta}\longrightarrow b_k>0,\qquad
 kC h(b_k)=1,\qquad
 \frac{\operatorname{Res}_{z=-\sigma_\delta} A_\delta(z)}{\delta}
   \longrightarrow \frac{1}{x_* k C[-h'(b_k)]}.
\]
At \(k=k_c\), any open-gap pole along small positive widths has depth \(o(\delta)\). Existence in that case depends on the subleading edge margin \(1-\gamma_\delta J_\delta\).

For the proof evaluate the gap denominator at \(z=-\tau_\delta+\delta b\). Write \(s=\tau_\delta+\delta y\) in the first stencil, which multiplies the same \(F(y)\) as above by \((y+b)^{-1}\) in place of \(y^{-1}\). Specifically
\[
 Q_\delta(-\tau_\delta+\delta b)
  =1-\gamma_\delta(\tau_\delta-\delta b)
    D_*(\delta)\delta^{3/2}
    \int_0^\infty \frac{F(y)}{(y+b)(\tau_\delta+\delta y)^{3/2}}\,dy+o(1).
\]
On every compact \(0\le b\le B\), the first integral is dominated by a constant times \(F(y)/y\). The \(b\)-derivative is dominated by a constant times \(F(y)/y^2\), also integrable. All nonleading stencils and the base have their thresholds separated by a fixed gap and their contributions are \(O(\gamma_\delta)\), uniformly with the first \(b\)-derivative there. Tonelli's theorem gives
\[
 \int_0^\infty \frac{F(y)}{y+b}\,dy
 =\frac{3\pi}{4}\int_{[0,1]^2}\frac{du\,dv}{\sqrt{b+u+v}}=h(b).
\]
Thus the rescaled denominator and its first derivative converge uniformly on compact \(b\)-intervals to \(1-k C h(b)\) and \(-k C h'(b)\). The function \(h\) is positive and strictly decreasing to zero. The exact gap denominator is strictly increasing in \(b\), so its edge value fixes existence. In the supercritical case choose fixed \(b\)-brackets on each side of \(b_k\) to obtain convergence of the unique zero. Substituting its derivative into the residue formula gives the result. At the critical scaling the limit is positive at each \(b>0\), proving the depth bound whenever an open-gap pole exists.

The exact endpoint threshold is \(\gamma_{\rm crit}(\delta)=1/J_\delta\). As the finite-width gap derivative has a finite positive edge limit, its endpoint atom at equality has residue \(\delta/[x_*k_c C(-h'(0))]+o(\delta)\). The endpoint continuum is locally integrable as in the quadratic-threshold argument above, because the first stencil's density starts as a positive multiple of \((s-\tau_\delta)^{3/2}\) for each fixed width.

## The first correction on the critical coupling line

For the six-order translated construction the edge has the expansion
\[
 J_\delta=C h(0)\delta^{-1/2}+J_{\rm fin}+O(\sqrt{\delta}),\qquad
 J_{\rm fin}
   =x_* \int_{x_*}^\infty\frac{g_{\rm other}(s)}{s-x_*}\,ds
      -3w_*x_*^2>0 .
\]
Here \(g_{\rm other}=g_{\rm base}+\sum_{i\ne *}w_ix_i^3K_{x_i}\) collects the separated parts of the limiting cut. In particular, the pure leading coupling \(\gamma_\delta=k_c\sqrt{\delta}\) is supercritical at small widths. Its pole is inside the gap at depth of order \(\delta^{3/2}\) below the first threshold.

### Finite edge coefficient

The analytic moment map used to solve for the positive nodes and weights is even in \(\delta\), by reflection of the tent variable. Local uniqueness in the implicit function theorem gives \(x_i(\delta)=x_i+O(\delta^2)\) and \(w_i(\delta)=w_i+O(\delta^2)\). For \(r>\sigma>0\), exact integration with \(s=r/(1-y^2)\) yields
\[
 \sigma\int_0^\infty\frac{K_r(s)}{s-\sigma}\,ds
   =\frac32\left[
      \frac{\arctan\sqrt{\sigma/(r-\sigma)}}{\sqrt{\sigma(r-\sigma)}}-\frac1r
     \right].
\]
For the first stencil put \(\sigma=\tau_\delta=x_*(\delta)-\delta\) and \(r=\tau_\delta+\delta y\), with \(0<y\le2\). The bracket is
\[
 \frac{\pi}{2\sqrt{\tau_\delta\delta y}}-\frac1{\tau_\delta}-\frac1r+O(\delta),
\]
uniformly in \(y\), by expanding the arctangent of the reciprocal argument. It is integrated against \(D_*(\delta)\delta^2\min(y,2-y)\,dy\). The leading integral reproduces \(C h(0)\delta^{-1/2}\) with an error \(O(\sqrt\delta)\) from \(\tau_\delta-x_*=O(\delta)\). The two inverse terms give \(-3w_*x_*^2+O(\delta)\), since the tent has area one. For the other stencils their centers stay a positive distance from \(\sigma\). The displayed transform and its first derivatives in \(r,\sigma\) are bounded there on the required compact sets. Averaging over the tent gives their limiting values with an error \(O(\delta)\). The same error bound holds for the base spectrum supported above one.

To check the sign, \(7/10<x_*<71/100\) by the node bounds, and \(w_*\le v_1<37/1000\) by the zeroth moment. The largest center \(x_{\rm far}\) exceeds \(20\), with weight \(w_{\rm far}>1/100\). This weight bound follows from the degree-two Lagrange interpolation formula at the smallest inverse node \(z_{\rm far}\). With the other nodes denoted \(z',z''\), it gives
\[
 w_{\rm far}=\frac{v_3-(z'+z'')v_2+z'z''v_1}
                    {(z'-z_{\rm far})(z''-z_{\rm far})}.
\]
The bound follows by enclosing the numerator and denominator separately using the rational node intervals. The kernel obeys \(\int K_r(s)/s\,ds=1/r^2\). The far stencil alone contributes more than \(x_*w_{\rm far}x_{\rm far}>0.14\) to the positive integral in \(J_{\rm fin}\), while \(3w_*x_*^2<3(0.037)(0.71)^2<0.056\). This gives strict positivity without using a numerical pole calculation.

### Pole depth and residue under the first detuning

Inverting the edge integral gives
\[
 \gamma_{\rm crit}(\delta)
  =k_c\sqrt{\delta} - k_c^2 J_{\rm fin}\delta+O(\delta^{3/2}).
\]
If \(\gamma_\delta=k_c\sqrt{\delta}+\ell\delta+o(\delta)\), set \(\ell_c=-k_c^2 J_{\rm fin}\). For \(\ell<\ell_c\) there is no gap pole at sufficiently small width. For \(\ell>\ell_c\) the gap pole satisfies
\[
 \frac{\tau_\delta-\sigma_\delta}{\delta^{3/2}}
    \longrightarrow
      \frac{k_c J_{\rm fin}+\ell/k_c}{k_c C[-h'(0)]}>0,\qquad
 \frac{\operatorname{Res} A_\delta}{\delta}
    \longrightarrow \frac1{x_*k_c C[-h'(0)]}.
\]
Indeed \(Q_\delta(-\tau_\delta)=-\sqrt\delta(k_c J_{\rm fin}+\ell/k_c)+o(\sqrt\delta)\), and its derivative in the rescaled depth \(b\) converges uniformly near zero to a function with value \(k_c C[-h'(0)]>0\). The mean-value theorem then gives the depth. The same derivative limit gives the residue. At \(\ell=\ell_c\), the higher terms in the margin determine the pole. At the exact \(\gamma_{\rm crit}(\delta)\) the pole is at the edge.

## The rescaled scalar measure near the narrowing edge

Take \(\gamma_\delta/\sqrt\delta\to k>0\) in the translated family above. Keep the notation \(C=w_*x_*^{5/2}\), \(k_c=1/[C h(0)]\), and \(\tau_\delta=x_*(\delta)-\delta\). Let \(\mathcal M_\delta\) be the positive spectral measure in the Einstein-subtracted scalar exchange \(A_\delta(z)\). Define the rescaled measure by pushing \(\delta^{-1}\mathcal M_\delta(ds)\) forward under \(y=(s-\tau_\delta)/\delta\). Then it converges vaguely to a measure with edge continuum
\[
 \frac{k C\,F(y)}{x_*|1-k C h(-y+i0)|^2}\,dy,\qquad y>0,
 \quad
 F(y)=y^{3/2}-2(y-1)_+^{3/2}+(y-2)_+^{3/2}.
\]
For \(k>k_c\) it also has an atom at \(y=-b_k\), with mass
\[
 [x_*kC(-h'(b_k))]^{-1}.
\]
At \(k=k_c\) it has the atom at \(y=0\) with the same expression at \(b_k=0\). This limiting atom occurs for every approach to the critical scaled coupling, including approaches with no finite-width open-gap pole. For \(k<k_c\) there is only the continuum.

### Transform convergence and inversion

For each fixed width, \(A_\delta\) has a positive Stieltjes measure. One way to check this is
\[
 A_\delta(z)^{-1}=z+\frac{1}{\gamma_\delta L_\delta(z)},\qquad
 L_\delta(z)=\int_{\tau_\delta}^\infty\frac{g_\delta(s)}{z+s}\,ds.
\]
The reciprocal of the nonzero Stieltjes function \(L_\delta\) has nonnegative imaginary part in the upper half-plane. Thus \(A_\delta\) has nonpositive imaginary part there and is positive at positive real \(z\). The Stieltjes characterization yields the measure. The high-energy limit is zero, so the constant contact vanishes. The limit at \(z=0\) is finite because the thresholds are gapped, so there is no atom at squared mass zero. The gap and cut analysis above gives support in the continuum above \(\tau_\delta\) together with the one possible scalar atom. [Stieltjes characterization, Corollary 7.4](https://www.degruyterbrill.com/document/doi/10.1515/9783110269338/html)

For real \(b>0\) sufficiently large, the rescaled transform is exactly
\[
 A_\delta(-\tau_\delta+\delta b)
   =\int\frac{1}{b+y}\,d\nu_\delta(y)
   \longrightarrow \frac{1}{x_*}\left(\frac{1}{1-kC h(b)}-1\right)=:S(b).
\]
Choose \(B>0\) large enough that the measures \(\nu_\delta\) have support in \([-B,\infty)\) for all sufficiently small widths. This follows from the depth classification above, which also bounds any pole along the critical line. For \(b_0>B\), the measures \(d\nu_\delta/(b_0+y)\) have uniformly bounded total mass and hence weak subsequences on the one-point compactification of the half-line. Let \(c_\infty\) be the mass at infinity of such a subsequence and \(\nu\) its unweighted finite-location measure. For every \(b>b_0\), the function \((b_0+y)/(b+y)\) is continuous on the compactification and equals one at infinity. The limit gives
\[
 S(b)=c_\infty+\int\frac{d\nu(y)}{b+y}.
\]
The positive integral tends to zero as \(b\to\infty\) by dominated convergence with the weighted finite measure. Since \(h(b)\to0\), this gives \(c_\infty=0\). Uniqueness of the Stieltjes transform fixes the subsequential measure. This proves vague convergence.

The analytic profile \(h\) is the Stieltjes transform of \(F\). Its branch value satisfies \(\mathrm{Im}\,h(-y+i0)=-\pi F(y)\), with \(F(y)>0\) for \(y>0\). Taking the imaginary part of \(S\) gives the displayed density. On every compact interval in \(y>0\) these boundary values are continuous and the denominator is bounded away from zero. Thus inversion there gives an absolutely continuous measure, including across \(y=1,2\). On \(y<0\) the only possible singularity is the simple zero of \(1-kC h\), and its residue is the stated mass. Near \(b=0\),
\[
 h(b)=h(0)+h'(0)b+\pi b^{3/2}+O(b^2),
 \qquad h'(0)=\tfrac{3\pi}{2}(\sqrt2-2)<0 .
\]
At criticality, \(bS(b)\) tends to the stated positive endpoint mass, so the limit has a threshold atom. Its remaining continuum density behaves like a positive constant times \(y^{-1/2}\) at zero and is locally integrable. Below or above criticality the boundary density is \(O(y^{3/2})\) near zero. These statements concern the rescaled flat spectral measure.

## Replay

Run the script from this directory.

    python3 ch39-radiation-scalar-exchange.py

The script checks the three closed-form integrals using independent quadrature, finds the open-gap pole and its positive residue, and verifies the critical endpoint weight and the leading cut coefficient.

The thin-width replay checks the rescaled first-stencil gap integral, the limiting pole and the tensor normalization. In the joint scaling it compares the scaled pole depth and residue of the leading stencil with the limiting formulas. It uses the limiting centers and weights to verify the leading terms and checks the finite edge coefficient and the rescaled critical depth at two widths.

The near-edge measure replay reconstructs the limiting transform from the continuum and any isolated atom at three couplings. At criticality it verifies the transform contribution of the atom separately.
