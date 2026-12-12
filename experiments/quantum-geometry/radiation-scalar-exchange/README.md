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


## Replay

Run the script from this directory.

    python3 ch39-radiation-scalar-exchange.py

The script checks the three closed-form integrals using independent quadrature, finds the open-gap pole and its positive residue, and verifies the critical endpoint weight and the leading cut coefficient.
