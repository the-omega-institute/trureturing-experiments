# The marked acoustic chart and comoving curvature

On an expanding flat three-torus with a pure ADM marked barotrope and \(0<w<1\), the reduced metric scalar in the log-volume clock admits an exact canonical change to the comoving-curvature oscillator. The chart uses both the metric shape and its canonical momentum. Its change of positive-frequency polarization is square summable on the torus. [Research issue #2144](https://github.com/the-omega-institute/trureturing-experiments/issues/2144) · [Acoustic scalar evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/2148)

## The comoving readout

Use conformal time \(\eta\), scale factor \(\ell\), Hubble rate \(h\) in proper time, \(\mathcal H=h\ell\), and background coordinate volume \(V=\ell^3\). Write \(\rho\) and \(p_{\rm fluid}=w\rho\) for the background rest energy and pressure. For the nonzero Fourier wave vector \(k\), put \(r=|k|\), \(n=k/r\), and let \(u(3n\otimes n-I)\) be the uniform-volume scalar metric shape divided by \(\ell^2\). In the longitudinal scalar decomposition \(\delta\gamma_{ij}/\ell^2=2\psi\delta_{ij}+2\partial_i\partial_j E\), this gives \(\psi=-u/2\).

Let \(p\) be the canonical shape momentum and \(T_1\) the first trace correction on the scalar graph. Set \(W=p+T_1\). The spatial constraints in the material gauge give the fluid label momentum \(\Pi_i=(2/3)\partial_i W\) to first order. The ADM matter momentum is minus the fluid momentum density, so the covariant fluid four-velocity perturbation satisfies \(U_i=-\Pi_i/[V(\rho+p_{\rm fluid})]\). Write \(U_i/\ell=\partial_i B\), with
\[
B=-\frac{2W}{3\ell V(\rho+p_{\rm fluid})}.
\]
For the linear time displacement \(\widetilde\eta=\eta+T\), the new curvature coefficient is \(\widetilde\psi=\psi-\mathcal H T\) and the new velocity potential is \(\widetilde B=B+T\). Thus \(\mathcal R_{\rm c}=\psi+\mathcal H B\) is the scalar curvature amplitude on fluid-orthogonal slices. The sign convention here uses \(+2\psi\) for the spatial metric perturbation.

Put \(\nu=(1+3w)/2\) and \(X=2r^2/[9(1+w)\mathcal H^2]\). The previously solved marked scalar mode has \(W=\mu u'-\zeta u\), with
\[
\mu=\frac{3M_P^2\ell^2}{2(1+X)},\qquad
\zeta=\frac{(r^2/\mathcal H^2)hM_P^2V}{2(1+X)}.
\]
The background equation \(\rho=3M_P^2h^2\) and these coefficients give
\[
\mathcal R_{\rm c}=-\frac{1}{2(1+X)}
\left(u+\frac{u'}{(1+\nu)\mathcal H}\right).
\]
The comoving readout therefore uses the shape and its derivative on the uniform-volume slices. [Curvature action for a barotropic fluid, Garriga and Mukhanov, Eqs. (25)–(28)](https://arxiv.org/pdf/hep-th/9904176#page=6)

## An exact canonical map

Let \((v,\pi=v')\) be the marked conformal acoustic pair, so \(v=bu\) with \(b=\sqrt\mu\), and write \(y=X/(1+X)\), \(\sigma=w r^2\). Then \(b'/b=\mathcal H(1-\nu y)\) and
\[
W_a=\sigma-\mathcal H^2[(1-\nu)+\nu^2y+3\nu^2y^2],\qquad
v''+W_a v=0 .
\]
For the standard comoving canonical normalization take \(z_s=\ell M_P\sqrt{3(1+w)/w}\) and \(x=z_s\mathcal R_{\rm c}\). The readout above yields
\[
x=-F(gv+\pi),\qquad F=\sqrt{y/\sigma},\qquad g=\nu(1+y)\mathcal H .
\]
Define \(a=F'/F=\nu\mathcal H(1-y)\), \(d=2\nu\mathcal H\), and
\(k_*=-\sigma+\mathcal H^2[(1-\nu)+2\nu^2y]\). Differentiation gives \(p_x=x'=-F(k_*v+d\pi)\). In matrix form
\[
 \begin{pmatrix}x\\p_x\end{pmatrix}
 =S\begin{pmatrix}v\\\pi\end{pmatrix},\qquad
 S=-F\begin{pmatrix}g&1\\k_*&d\end{pmatrix}.
\]
The determinant is \(F^2(gd-k_*)=F^2\sigma/y=1\). This makes \(S\) symplectic in the real oscillator variables with the same canonical normalization as the curvature action.

Let \(W_c=\sigma-(1-\nu)\mathcal H^2\) and \(A_j=\bigl(\begin{smallmatrix}0&1\\-W_j&0\end{smallmatrix}\bigr)\) for \(j=a,c\). The Friedmann derivative \(\mathcal H'=-\nu\mathcal H^2\) and \(y'=2\nu\mathcal H y(1-y)\) give
\[
               S'+SA_a=A_cS .
\]
In the first row the two identities are \(g'+ag-W_a=k_*\) and \(a+g=d\). The second row uses \(d'+ad+k_*+W_c=0\) and
\[
 k_*'+ak_*-dW_a+W_cg
 =2\nu\mathcal H\left[\mathcal H^2(2\nu-1)(1+\nu)y-\sigma(1-y)\right]=0 .
\]
The last equality uses \(X=\sigma/[(2\nu-1)(1+\nu)\mathcal H^2]\). As a check, \(z_s''/z_s=(1-\nu)\mathcal H^2\), so \(x''+[w r^2-z_s''/z_s]x=0\). For radiation \(\nu=1\), this is the exact constant-frequency oscillator at every nonzero mode. If \(M_a\) and \(M_c\) are the acoustic and curvature transfers across the same interval, they obey \(S(\eta_1)M_a=M_c S(\eta_0)\).

## Fock comparison

Use the same reference frequency \(\varpi=\sqrt{\sigma}\) for the two real canonical pairs at a fixed slice, with complex coordinates formed as \((\sqrt{\varpi}\,q+i p/\sqrt{\varpi})/\sqrt2\). The antilinear coefficient of \(S\) is
\[
\beta_S
=\frac{F}{2}\left[
a-i\,\frac{\mathcal H^2[(1-\nu)+2\nu^2y]}{\varpi}\right].
\]
On a fixed compact, positive-volume interval, \(F=O(r^{-1})\), \(1-y=O(r^{-2})\), and \(\mathcal H\) is bounded. The real part of \(\beta_S\) is \(O(r^{-3})\) and the imaginary part is \(O(r^{-2})\). Thus the creation part is Hilbert–Schmidt on the three-dimensional lattice. The bounded symplectic transformation at each endpoint has a Fock implementer, and the finite-interval transfer relation holds at the level of the canonical observables in these equivalent representations. In the benchmark \(w=1/3\), \(\ell=\eta\), the high-frequency limit of \(r^2|\beta_S|\) is \(3/\eta^2\).

This comparison concerns the linear irrotational scalar of the pure ADM model, with each nonzero real Fourier oscillator included. The coupled scalar sector with additional fields and the interacting quantum constraint remain open.

## Replay

    python3 -B ch39-comoving-curvature.py

The first controls use exact rational arithmetic for the determinant and the four matrix transport identities after removing the common factor \(-F\). The radiation checks conjugate an exact rotation back to the marked chart and compare it with direct integration. At \(w=1/5\) both transfers are integrated independently and compared under step refinement. The script also evaluates the normalized endpoint creation coefficients over increasing radii.
