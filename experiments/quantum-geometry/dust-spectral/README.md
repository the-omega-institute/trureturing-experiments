# Cube-root growth in the coupled frozen dust model

At the physical scalar-speed resonance of the positive dust reference, the full frozen compatible harmonic evolution has a growing Fourier eigenvalue. Its positive real part grows as the cube root of spatial frequency. The pressureless velocity–density coupling and the density source of the scalar wave both enter the coefficient. [Research issue #1834](https://github.com/the-omega-institute/trureturing-experiments/issues/1834) · [Physical scalar resonance](https://github.com/the-omega-institute/trureturing-experiments/tree/99cf05f5415c075e0236ddbebc88cfb1f36717a3/experiments/quantum-geometry/dust-characteristics)

## The density source on the signed scalar wave

Freeze in the Gaussian orthonormal frame of a balanced positive-density cell, with dust coordinate velocity \(b=c_s e\), \(c_s=\sqrt7/5\). Use a Fourier ray \(\kappa=\rho e\), \(\rho>0\), and \(\xi=(-c_s,e)\). The positive-frequency scalar has time exponent \(-ic_s\rho\). The unperturbed dust coordinate mass density is \(D>0\), the normalized velocity is \(u_{\rm d}=u_{\rm d}^0 v\) for \(v=(1,c_s e)\) and \(u_{\rm d}^0=(1-c_s^2)^{-1/2}\). The scalar squared-velocity coefficient in the common gravitational prefactor \(m/2=M_P^2/2\) is \(\mathcal K=50/7\). [Curved LRS scalar principal action](https://github.com/the-omega-institute/trureturing-experiments/tree/69e0f032487f33b4971d27bfce01b52899f77b37/experiments/quantum-geometry/curved-full-state) · [Exact dust constraints](https://github.com/the-omega-institute/trureturing-experiments/tree/b32a167405871266b2c128abf899f57713e2bc76/experiments/quantum-geometry/curved-dust)

The dust stress associated with \(D=\sqrt{-g}\,\rho_{\rm d}u_{\rm d}^0\) is \(\sqrt{-g}T^{\mu\nu}=D u_{\rm d}^0 v^\mu v^\nu\). At fixed metric and velocity, a variation \(d\) of coordinate mass therefore gives stress \(d u_{\rm d}^0 v^\mu v^\nu\) in density variables. Its principal Ward contraction vanishes because \(\xi(v)=0\). The metric Euler source has the factor \(1/2\) from the variation with respect to the covariant metric. If the physical scalar is normalized by its transverse trace amplitude \(\psi\), the previous scalar reconstruction gives \(h(v,v)=64\psi/25\). The projected force on \(\psi\) is consequently \(\mathcal S d\), where
\[
 \mathcal S=\frac{32}{25}u_{\rm d}^0.
\]

This contraction also gives the source residue in the separated harmonic companion. Denote the ungauged principal Euler pencil by \(P\), the principal gauge map by \(R\), and the gauge addition by \(GC\), so that the gauge-fixed pencil is \(Q=P+GC\). At the scalar characteristic, \(R^*P=0\), \(P=P^*\), and the separated auxiliary speeds give invertible \(R^*G\) and \(CR\). Choose the harmonic physical scalar representative \(x\) with \(Px=Cx=0\). The row
\[
 y^*=x^*\bigl(I-G(R^*G)^{-1}R^*\bigr)
\]
is left null for \(Q\) and annihilates \(G\). It pairs with the density source just as \(x^*\) does because the source is Ward-compatible. For differentiation in the temporal pencil variable, \(R^*P'x=0\) by differentiating \(R^*P=0\), and hence \(y^*Q'x=x^*P'x\). The latter equals the derivative of the reduced scalar pencil, by stationarity in the eliminated variables and principal gauge invariance. The signed wave source therefore coincides with the one obtained by projecting the scalar companion for \(\ddot\psi+c_s^2\rho^2\psi=\mathcal S d/(m\mathcal K)\).

In the variables \((i\rho\psi,\dot\psi)\), normalize the signed right vector by \((1,-c_s)\), whose left row is \((1/2,-1/(2c_s))\). For its amplitude \(s\), the order-zero density entry is
\[
 B_s=-\frac{\mathcal S}{2c_s m\mathcal K}.
\]
The geodesic force entry \(\mathcal F=576/625\) is the coefficient of \(i\rho\psi e\) in the coordinate velocity equation. In the one-derivative velocity variable \(\nu=i\rho\,\delta b\), its signed scalar entry is \(i\rho\mathcal F e\,s\). The density equation has the entry \(-D e\cdot\nu\).

## The full frozen eigenvalue

Use the spectral parameter \(\lambda=-ic_s\rho+\rho^{1/3}\zeta\). Decompose the compatible wave variables into the simple signed scalar amplitude \(s\) and the other wave bands \(w\). All eigenvalues of the wave companion on \(w\) stay a fixed positive distance in speed from \(-c_s\), including both auxiliary groups. The resolvent of their shifted block has norm \(O(\rho^{-1})\), uniformly for \(\zeta\) on bounded disks and after the bounded lower-order perturbation. In the full frozen system the wave equation has order-zero source from the density and order \(O(\rho^{-1})\) from \(\nu\), since stress is algebraic in \(\delta b\). The \(\nu\) equation has no direct density source. In densitized mass variables the density equation has no metric-derivative source and its remaining velocity terms are \(O(\rho^{-1})\) beyond the indicated divergence. The other frozen terms in the staggered system are bounded.

Scale \(s\) at order one, \(\nu=\rho^{2/3}u\), and \(d=\rho^{1/3}d_0\). Eliminating \(w\) gives \(w=O(\rho^{-2/3})(|s|+|u|+|d_0|)\) uniformly on those disks. Divide each remaining row by its unknown's scale times \(\rho^{1/3}\). The resulting matrix tends at rate \(O(\rho^{-1/3})\) to the equations
\[
 \zeta s=B_s d_0,\qquad
 \zeta u=i\mathcal F e\,s,\qquad
 \zeta d_0=-D e\cdot u.
\]
The transverse velocity directions provide the factor \(\zeta^2\) in the limiting determinant. The remaining factor is \(\zeta^3-i\kappa_0\), where
\[
 \kappa_0=\frac{D\mathcal F\mathcal S}{2c_s m\mathcal K}
        =\frac{10752 D}{15625\sqrt{14}\,m}>0.
\]
Each nonzero root is simple. By Rouché's theorem on small disks around these roots, the full frozen determinant has corresponding roots. The uniform \(O(\rho^{-1/3})\) error and the simple-root lower bound give \(\zeta(\rho)=\zeta_*+O(\rho^{-1/3})\). In particular the root \(\zeta_*=\kappa_0^{1/3}e^{i\pi/6}\) yields
\[
 \operatorname{Re}\lambda
    =\frac{\sqrt3}{2}\kappa_0^{1/3}\rho^{1/3}+O(1).
\]
Thus no bound on this frozen evolution at any fixed positive time can allow only a fixed number of Sobolev derivatives of loss. Along the high-frequency Fourier ray, the exact frozen eigenvectors are amplified by a factor exceeding every polynomial in \(\rho\).

The analogous threefold resonance mechanism in mixtures coupled by drag has an independent literature. Here the entries come from the metric Ward-compatible density projection and the geodesic force. The exponential bound concerns the constant-coefficient harmonic equations with the defining derivative auxiliaries imposed. The separated harmonic auxiliary bands are included in this companion. Exact harmonic and normal constraint satisfaction of the finite-frequency growing eigenvectors remains open. Propagation of the full variable-coefficient gauge constraints and well-posedness of the nonlinear dust-coupled initial-value problem remain open. [Squire and Hopkins on matrix resonance in drag mixtures](https://arxiv.org/abs/1706.05020)

## Replay

Run the standard-library script with Python 3.

    python3 -B ch39-dust-spectral.py

It verifies the exact density, force and growth coefficient algebra. It also solves the retained scalar oscillator plus longitudinal velocity and density polynomial at five spatial frequencies, including the separated opposite scalar branch. It prints the scaled growing roots and checks their residuals. The full frozen companion and its bounded lower-order terms are controlled by the Schur argument above.
