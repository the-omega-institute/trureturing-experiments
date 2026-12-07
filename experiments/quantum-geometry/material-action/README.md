# Material-label action for the pressure-supported reference

The moving pressure-supported reference on the curved LRS torus has a covariant action in its three material labels. Its velocity Hessian is positive in the marked initial chart. An exact rotating-current datum carries a nonzero charge for a volume-preserving relabeling even though the coordinate translation constraints hold. [Pressure-supported evolution](https://github.com/the-omega-institute/trureturing-experiments/tree/4d85ed0de57fc81dbe33f2492a5cf15106edd6db/experiments/quantum-geometry/pressure-reference) · [Research issue #1841](https://github.com/the-omega-institute/trureturing-experiments/issues/1841)

## The action and its lift of the developed fluid

Let \(Z\) map spacetime to the marked material torus, with a fixed positive volume form \(\omega\) there. Put \(N=Z^*\omega\) and define \(J\) by \(\iota_J{\rm vol}_g=N\). On the timelike rank-three branch choose the orientation so \(J\) is future-directed. Then \(n=\sqrt{-g(J,J)}>0\), \(U=J/n\), \(U(Z)=0\), and \(\nabla_\mu J^\mu=0\) because \(dN=0\). Take
\[
 S_{\rm f}[Z,g]=-\int \rho(n)\,d{\rm vol}_g,\qquad
 \rho(n)=C n^{1+w},\quad C>0,\quad 0<w<1.
\]
The three-form is the standard material-space realization of number conservation. Its application here uses the exact moving reference branch and the marked periodic labels. [Brown's perfect-fluid actions](https://arxiv.org/abs/gr-qc/9304026) · [Matter-space pullback](https://arxiv.org/abs/1306.3345)

At fixed metric, a compactly supported variation \(\delta Z\) can be written as \(dZ(\eta)\) for a unique vector \(\eta\) orthogonal to \(U\). The derivative of \(N\) is \(\mathcal L_\eta N=d(\iota_\eta N)\), and the current varies by
\[
 \delta J^\mu=\nabla_\nu(\eta^\nu J^\mu-\eta^\mu J^\nu).
\]
With specific enthalpy \(h=\rho'(n)\), the first variation at fixed metric is \(\int h U_\mu\delta J^\mu\,d{\rm vol}_g\). After integrating by parts, the label equations are \(\iota_U d(h U^\flat)=0\), since this covector is orthogonal to \(U\) and \(\eta\) ranges over \(U^\perp\). Using \(p=nh-\rho\) and \(dp=n\,dh\) gives the isentropic relativistic Euler equation with \(p=w\rho\). The number conservation and equation of state give its energy equation.

At fixed labels the density \(\sqrt{-g}J^\mu\) stays fixed under metric variation. This gives \(\delta n=-\frac n2(g^{\mu\nu}+U^\mu U^\nu)\delta g_{\mu\nu}\) and hence
\[
 T^{\mu\nu}=(\rho+p)U^\mu U^\nu+p g^{\mu\nu}.
\]
Thus the action gives the same normal energy, momentum source and gravity coupling as the developed reference.

For a fixed positive-amplitude solution of the pressure-supported problem, take \(n=(\rho/C)^{1/(1+w)}\), set \(Z=x\) initially and advect its labels along \(U\). Choose the positive material form \(\omega\) to have coordinate density equal to \(\mathcal D=\sqrt{-g}\,nU^0\) on the marked initial slice. The pulled-back form and \(\iota_{nU}{\rm vol}_g\) agree on that slice. Both annihilate \(U\) and are carried by its flow, since both are closed. Their equality therefore propagates on the common small interval. This realizes the developed coupled Euler solution with the action at the selected amplitude. Proper time is recovered by transporting \(T\) with \(U(T)=1\) and the chosen initial synchronization.

## Positive Legendre velocity form and current

Use \(N_{\rm lapse}=1,B=0\) on the initial slice and let \(A^A{}_i=\partial_i Z^A\) be invertible. The coordinate drift \(b\) satisfies \(\dot Z=-A b\). At fixed configuration the quantity \(\mathcal D\) depends on the spatial label gradients and the material form, with no label time derivative. Set \(n_0=\mathcal D/\sqrt{\det\gamma}\) and \(\beta^2=\gamma_{ij}b^i b^j<1\). Then \(n=n_0\sqrt{1-\beta^2}\), so the coordinate Lagrangian density at fixed configuration is \(-K_0(1-\beta^2)^q\), where \(K_0=\sqrt{\det\gamma}C n_0^{1+w}>0\) and \(q=(1+w)/2\). Its Hessian in \(b\) is
\[
 2qK_0(1-\beta^2)^{q-2}
      \bigl((1-\beta^2)\gamma_{ij}+2(1-q)b_i b_j\bigr).
\]
This is strictly positive since \(q<1\). The invertible affine velocity map \(\dot Z=-A b\) then gives a positive Hessian in \(\dot Z\).

Writing \(\Pi_A=\partial\mathcal L_{\rm f}/\partial\dot Z^A\), the same calculation yields
\[
 \Pi_A A^A{}_i
   =-\frac{\partial\mathcal L_{\rm f}}{\partial b^i}
   =-\sqrt{\det\gamma}\,(\rho+p)\Gamma^2 b_i=\mathcal J_i,\qquad
 \Gamma=(1-\beta^2)^{-1/2}.
\]
This is the canonical momentum density used in the exact spatial constraint. The sign follows from advecting material labels with the physical velocity.

## A relabeling with nonzero charge

For a vector field \(\eta_{\rm mat}\) on the material torus preserving \(\omega\), the infinitesimal action \(\delta Z=\eta_{\rm mat}(Z)\) fixes \(Z^*\omega\), giving a Noether symmetry. Its canonical charge on a periodic slice is
\[
 Q_{\eta_{\rm mat}}=\int\Pi_A\,\eta_{\rm mat}^A(Z)\,d^3x.
\]
There is no boundary flux on the torus. This action is on the matter labels at fixed metric. Its generators need not vanish on the spatial diffeomorphism constraint surface.

For an example take \(\mu=1\) and \(j=\jmath(\cos z,\sin z,0)\) with \(0<\jmath<1\), on the curved slice at \(s=1\). The prescribed current has zero spatial mean, so the pressure-supported construction gives exact constraint data for small positive \(a\). All source profiles are independent of \(x,y\). Translation equivariance and uniqueness of the projected solve make the conformal correction independent of \(x,y\) too. The recovered \(\mathcal D\), and hence the density of \(\omega\) on the marked target, depend only on its third label. The target vector field \(\eta_{\rm mat}=\cos Z^3\,\partial_{Z^1}\) therefore preserves \(\omega\). With \(Z=x\) on the initial slice, \(\Pi_i=aj_i\), and its charge is
\[
 Q_{\eta_{\rm mat}}=a\jmath\int_{\mathbb T^3}\cos^2 z\,d^3x
                  =\tfrac12 a\jmath\,\operatorname{Vol}_{\rm coord}>0.
\]
The coordinate translation charges vanish for the same exact data. This exhibits a material relabeling charge on the balanced branch and supplies a local action with canonical label variables. The quantum representation and finite-frequency relational Peierls construction remain open.

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-material-action.py

At \(w=1/4\), the seed with \(\jmath=10/17\) has \(\beta=1/2\). The replay checks the scaled longitudinal and transverse Hessian eigenvalues, the label-momentum sign, zero coordinate-translation means and nonzero normalized relabeling charge \(5a/17\). The last coefficient remains exact in the corrected constraints because \(\mathcal J_i=aj_i\) is prescribed.
