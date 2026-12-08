# Acoustic Fock propagation in the log-volume clock

On a compact expanding interval of flat FLRW on a three-torus, the pure ADM marked fluid with \(p_{\rm fluid}=w\rho\), \(0<w<1\), has a reduced scalar linear dynamics with a unitarily implementable acoustic propagation. The identification of the original metric shape and its momentum at two clock readings defines a different map. Its mode mixing grows as the cube of the wave number. At \(w=0\), the reduced conformal flow has a fixed-polarization obstruction of its own. [Research issue #2142](https://github.com/the-omega-institute/trureturing-experiments/issues/2142) · [Reduced scalar sound equation](https://github.com/the-omega-institute/trureturing-experiments/pull/2146)

## Canonical acoustic variables

Take the flat homogeneous expanding solution with scale factor \(\ell>0\), physical Hubble rate \(h>0\), and \(V=\ell^3\). The background contains the single marked barotrope and has zero cosmological constant. The interval stays away from the initial singularity. Use the homogeneous log-volume clock \(Q\) and conformal time \(\eta\), so \(f=d\eta/dQ=(2h\ell)^{-1}\). A nonzero lattice wave vector \(k\) has \(r=|k|\). In the flat background the scalar logarithmic metric shape is \(u(3n\otimes n-I)\), where \(n=k/r\). Its normalization agrees with the plane profile \(u\,\operatorname{diag}(2,-1,-1)\). Translation invariance makes the quadratic form diagonal in Fourier blocks. Within a block the isotropic symbol preserves the scalar subspace, since contractions use the flat metric and \(k\). Evaluating those contractions in an auxiliary frame along \(n\) recovers the plane formula for each actual lattice vector. Take one oscillator for each real scalar sine or cosine coefficient.

Write \(T\) for the trace momentum and \(p\) for the canonical metric-shape momentum. The linear scalar constraint graph has \(T_1=-d r^2u\), with \(d=M_P^2V/(2h\ell^2)>0\). Let
\[
\mathcal R=\frac{r^2}{h^2\ell^2},\qquad
X=\frac{2\mathcal R}{9(1+w)},\qquad
A=\frac{1+X}{6hM_P^2V},\qquad B=\mathcal R/6,\qquad
\zeta=\frac{B}{2A}.
\]
The two time-dependent shifts in the scalar calculation give \(J=p-d r^2u+\zeta u\) and
\[
\Omega_r^2=\mathcal R\left(\frac w4-\frac{1+3w}{12(1+X)}\right).
\]
Eliminating \(J\) gives the mode Lagrangian \(((du/dQ)^2-\Omega_r^2u^2)/(4A)\) in \(Q\). In \(\eta\) it is \(\mu(u'^2-(\Omega_r^2/f^2)u^2)/2\), where primes denote \(d/d\eta\) and
\[
\mu=\frac{f}{2A}=\frac{3M_P^2\ell^2}{2(1+X)}.
\]
With \(b=\sqrt{\mu}\) and \(v=bu\), integration of the cross term by parts gives the canonical pair \((v,\pi=v')\) and the conformal equation
\[
v''+\omega_r^2v=0,\qquad \omega_r^2=\frac{\Omega_r^2}{f^2}-\frac{b''}{b}.
\]
At each slice this is a symplectic change of pair. Indeed \(J=\mu u'=b\pi-bb'u\), so \(u=v/b\), \(p=b\pi+g_r u\), where \(g_r=d r^2-\zeta-bb'\).

For constant \(w\), put \(\mathcal H=h\ell\), \(\nu=(1+3w)/2\), and \(y=X/(1+X)\). The Friedmann background gives \(\ell'/\ell=\mathcal H\), \(\mathcal H'=-\nu\mathcal H^2\), \(y'=2\nu\mathcal H y(1-y)\). Differentiating \(b'/b=\mathcal H(1-\nu y)\) yields the exact frequency
\[
\omega_r^2=w r^2-\mathcal H^2\big[(1-\nu)+\nu^2 y+3\nu^2 y^2\big].
\]
Thus \(V_r=\omega_r^2-wr^2\) and all of its fixed-order time derivatives are bounded uniformly in \(r\) on each fixed compact interval. This follows from \(0\le y<1\), the polynomial equation for \(y'\), and smooth bounded background coefficients.

## Actual propagation in the acoustic representation

For \(w>0\), use the fixed reference frequency \(\varpi=\sqrt{w}\,r\) and the normalized coordinate \(z=(\sqrt{\varpi}\,v+i\pi/\sqrt{\varpi})/\sqrt2\). The evolution reads
\[
z'=-i\lambda_r z-i\frac{V_r}{2\varpi}\bar z,\qquad
\lambda_r=\varpi+\frac{V_r}{2\varpi}.
\]
In the rotating variable \(a=e^{i\phi}z\), \(\phi'=\lambda_r\) and \(\phi(\eta_0)=0\), the off-diagonal coefficient is \(m e^{2i\phi}\), \(m=-iV_r/(2\varpi)\). Write \(a=\alpha z_0+\beta\bar z_0\). On the interval \(\alpha,\beta\) are uniformly bounded by the integral equation, since \(|m|=O(r^{-1})\). Also \(\beta'=m e^{2i\phi}\bar\alpha\) and \(|\alpha'|=O(r^{-1})\). For sufficiently large \(r\), \(\lambda_r\) is bounded below by a positive multiple of \(r\). Integrating \(\beta'\) using \((e^{2i\phi})'=2i\lambda_r e^{2i\phi}\) gives two boundary terms and an integral, each \(O(r^{-2})\), since both \(m\bar\alpha/\lambda_r\) and its derivative have that bound. The final diagonal phase leaves \(|\beta|\) unchanged.

The lattice sum of \(|\beta|^2\) converges in dimension three, since \(\sum_{k\ne0}|k|^{-4}<\infty\). The diagonal evolution is also bounded in the normalized one-particle norm. The bosonic implementability criterion then gives a unitary implementing the scalar linear canonical flow for each pair of slices in the interval. A finite set of low modes can use any fixed positive reference frequencies, including modes with negative instantaneous \(\omega_r^2\). [Compact-space Fock criterion and time-dependent mass](https://arxiv.org/abs/1106.5000)

## Identity comparison in metric-shape coordinates

Hold the numerical values of \(u,p\) fixed across distinct expanding slices \(\eta_0,\eta_1\). Let \(b_i,g_i\) be the coefficients at those slices for the same \(r\). The induced map on acoustic pairs is
\[
v_1=\frac{b_1}{b_0}v_0,\qquad
\pi_1=\frac{b_0}{b_1}\pi_0+\frac{g_0-g_1}{b_0b_1}v_0 .
\]
Its determinant is one. In normalized acoustic coordinates its antilinear coefficient is
\[
\beta_{\rm id}=\frac12\left(\frac{b_1}{b_0}-\frac{b_0}{b_1}\right)
                +i\frac{g_0-g_1}{2\varpi b_0b_1}.
\]
As \(r\to\infty\), \(r b_i\to c_i=(3/2)\sqrt{3(1+w)}\,M_P h_i\ell_i^2>0\), with \(M_P>0\). Also \(\zeta=O(1)\), \(bb'=O(r^{-2})\), and \(g_i=d_i r^2+O(1)\). Since \(d\) is proportional to \(\ell^{(5+3w)/2}\) on the expanding solution, \(d_0\ne d_1\). It follows that
\[
\frac{\beta_{\rm id}}{r^3}\longrightarrow
i\,\frac{d_0-d_1}{2\sqrt w\,c_0c_1}\ne0 .
\]
The identity in \((u,p)\) therefore induces an unbounded transformation in the acoustic norm, with divergent creation sum. By contrast, comparison in the acoustic representation along actual propagation keeps the original mode evolution and its canonical shifts together.

## The dust boundary

For \(w=0\), the same reduced conformal pair gives \(\nu=1/2\) and
\[
-\omega_r^2=\mathcal H^2\left(\frac12+\frac y4+\frac{3y^2}4\right).
\]
For \(\eta_1>\eta_0\) this is bounded below by \(a_*=\tfrac12\min_{[\eta_0,\eta_1]}\mathcal H^2>0\), uniformly in \(r\). The two solutions \(v_1,v_2\) with initial pairs \((1,0),(0,1)\) satisfy the Volterra integral equation for \(v''=(-\omega_r^2)v\). Its positive kernel gives \(v_1(\eta)\ge1\) and \(v_2(\eta)\ge\eta-\eta_0\). Substitution bounds both diagonal entries \(v_1(\eta_1)\) and \(v_2'(\eta_1)\) of the real transfer matrix \(M_r\) below by \(1+a_*(\eta_1-\eta_0)^2/2\).

Choose any positive compatible complex structure for each real oscillator, held fixed between endpoints and allowed to vary with \(r\). The corresponding coefficients satisfy \(\operatorname{tr}M_r=2\operatorname{Re}\alpha\) and \(|\alpha|^2-|\beta|^2=1\). The uniform trace bound forces \(|\beta|^2\ge(\operatorname{tr}M_r/2)^2-1>0\) with a common positive lower bound. Dust propagation in these conformal variables fails the implementability criterion in this class of mode-diagonal fixed Fock representations. For fixed positive \(w\), the oscillatory gap used above grows with \(r\). The estimate for positive \(w\) therefore also identifies the singularity of the zero-sound-speed limit.

The finite dust transfer can also be evaluated directly. Set \(s=\eta-\eta_{\rm B}>0\), \(\alpha=r^2/18\), and \(y=\alpha s^2/(1+\alpha s^2)\). Two exact solutions are
\[
 v_{\rm d}(s)=\frac{1}{s\sqrt{1+\alpha s^2}},\qquad
 v_{\rm g}(s)=v_{\rm d}(s)\left(\frac{s^3}{3}+\frac{\alpha s^5}{5}\right).
\]
Indeed \(v_{\rm d}'/v_{\rm d}=-(1+y)/s\) and \(y'=2y(1-y)/s\) give \(v_{\rm d}''/v_{\rm d}=(2+y+3y^2)/s^2\). Integrating \(v_{\rm d}^{-2}\) gives the second solution and the unit Wronskian. The transfer is \(F(s_1)F(s_0)^{-1}\), where \(F\) has columns \((v_{\rm d},v_{\rm d}')^\mathsf T\) and \((v_{\rm g},v_{\rm g}')^\mathsf T\). The dust coefficient increases with \(\alpha\), since its derivative is \((1+6y)/(1+\alpha s^2)^2>0\). The variation formula for the transfer integrates this positive coefficient between forward evolution matrices with positive entries. Hence every entry of \(M_r\), including each trace contribution, increases strictly with \(\alpha\) on a nontrivial forward interval.

The uniform-volume shape modes are proportional to \(s^{-3}\) and \(1/3+\alpha s^2/5\). The comoving density contrast is a different observable. Write \(W=p+T_1\), and let \(m_0=V\rho\) be the background dust energy per coordinate volume. In the marked coordinates the density perturbation vanishes at fixed \(V\) and fixed marking. The linear momentum constraint gives \(U_i=-2\partial_i W/(3m_0)\) for the covariant fluid four-velocity component. The conformal time displacement \(2W/(3m_0\ell)\) to orthogonal slices yields \(\Delta_{\rm com}=2hW/m_0\). In the shape coordinates this is \(u'/[\mathcal H(1+X)]-(3/2)yu\). It sends the two shape modes to \(-3s^{-3}/2\) and \(-3\alpha s^2/10\), recovering the comoving dust decay and growth powers for \(r>0\). [Einstein–de Sitter density modes, Ellis and Bruni](https://doi.org/10.1103/PhysRevD.40.1804)

## Replay

    python3 -B ch39-acoustic-fock.py

The radiation replay uses \(\ell=\eta\), \(h=\eta^{-2}\), \(M_P=1\), and compares acoustic evolution and metric-shape identity between \(\eta=1\) and \(\eta=2\). The symplectic maps, the decay bound, and the growing coefficient are checked at finite frequencies. The dust replay compares the numerical transfer to the closed solution and to its large-\(r\) trace, obtained from the solutions \(\eta^3,\eta^{-2}\) of \(v''=6v/\eta^2\). The asymptotic and implementability statements use the analytic bounds above. Coupled matter and interacting quantum constraints remain open.
