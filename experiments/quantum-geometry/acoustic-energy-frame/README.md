# Instantaneous normalization and acoustic energy domains

For a finite block of linear oscillators with positive principal frequencies, using the full instantaneous frequency at each endpoint gives transport that preserves the reference energy form domain. The positive and negative frequency blocks stay separated at high wave number, including when eigenvalues cross within the positive block. In the marked radiation scalar, the endpoint normalization cancels the \(r^{-2}\) creation terms that account for the logarithmically divergent energy in the fixed chart. [Research issue #2158](https://github.com/the-omega-institute/trureturing-experiments/issues/2158) · [The fixed radiation chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2155)

## Finite oscillator blocks

On a fixed compact conformal-time interval, take real canonical blocks \(q_r,p_r\) of fixed dimension, with \(q_r'=p_r\) and \(p_r'=-K_r q_r\). For each nonzero Fourier wave number of magnitude \(r\), suppose
\[
                  K_r=r^2C^2+V_r .
\]
The real matrix \(C\) is fixed, symmetric and positive definite. The real symmetric \(V_r,V'_r,V''_r\) are uniformly bounded in \(r\). The assumptions allow direction dependence of \(V_r\) and repeated eigenvalues of \(C\). For all sufficiently large \(r\) the eigenvalues of \(K_r\) are comparable to \(r^2\). Write \(W=K_r^{1/2}\), \(B=W^{1/2}\), using positive matrix square roots. Any finitely many low modes can be assigned fixed positive compatible normalizations.

The instantaneous real pair \(x=Bq_r,\ y=B^{-1}p_r\) is canonical at each slice, since \(B\) is symmetric. Put \(L=B'B^{-1}\). The evolution is
\[
 x'=Lx+Wy,\qquad y'=-Wx-L^{\mathsf T}y.
\]
Thus \(z=(x+iy)/\sqrt2\) satisfies
\[
 z'=Az+S\bar z,\qquad
 A=-iW+D,\quad D=\tfrac12(L-L^{\mathsf T}),\quad S=\tfrac12(L+L^{\mathsf T}).
\]
The matrix \(A\) is skew-adjoint. Differentiating \(W^2=K_r\) gives \(WW'+W'W=V'_r\). Differentiating again gives \(WW''+W''W=V''_r-2(W')^2\). The inverse of \(Y\mapsto WY+YW\) has norm \(O(r^{-1})\), for example in the Frobenius norm, since every sum of two positive eigenvalues of \(W\) is comparable to \(r\). Hence \(W',W''=O(r^{-1})\). The same differentiation of \(B^2=W\) gives \(B',B''=O(r^{-3/2})\). It follows that \(L,L',D,D',S,S'=O(r^{-2})\).

To estimate the creation coefficient of the actual evolution, solve
\[
                         i(WY+YW)=S .
\]
The same bound and differentiation of the equation give \(Y,Y'=O(r^{-3})\). Let \(U'=AU\) be the unitary diagonal-block evolution. In its interaction picture the pairing is \(U^{-1}S\bar U\), and
\[
 (U^{-1}Y\bar U)'=U^{-1}\bigl(S+Y'+[Y,D]\bigr)\bar U .
\]
The time integral of the pairing over any subinterval is \(O(r^{-3})\). The doubled interaction equation is a bounded perturbation of the identity of size \(O(r^{-2})\) over the compact interval. Its first integral has off-diagonal size \(O(r^{-3})\), and the terms after that integral are bounded by \(O(r^{-4})\) from the integral equation. The actual creation matrix therefore satisfies \(\|\beta_r\|_{\mathrm{HS}}=O(r^{-3})\). The proof uses the Sylvester inverse for sums of positive frequencies, so no choice of individual eigenvectors or gaps between positive frequencies enters.

## Energy form domains

Use the reference energy \(H_0=d\Gamma(r I)\) or any positive fixed-speed reference with frequencies uniformly comparable to \(r\). On the three-torus
\[
                  \sum_{k\ne0}|k|\|\beta_{|k|}\|_{\mathrm{HS}}^2<\infty .
\]
In particular the creation part is Hilbert–Schmidt without the extra energy weight, and the transport has a Fock implementer. The linear coefficient \(\alpha_r\) is uniformly bounded.

Let \(a_j\) denote annihilators in a finite oscillator block. On its occupation form domain the canonical commutators give
\[
 \sum_i\Big\|\sum_j \beta_{ij}a_j^\dagger\psi\Big\|^2
 =\sum_i\Big\|\sum_j\overline{\beta_{ij}}a_j\psi\Big\|^2
 +\|\beta\|_{\mathrm{HS}}^2\|\psi\|^2 .
\]
Finite occupation approximations verify the identity first on a core and extend it to this form domain. Multiplying by \(r\) and summing proves that the transformed annihilation graph norm is bounded by a constant times the original energy graph norm. The same argument applies to the inverse symplectic transformation, whose creation matrix is \(-\beta^{\mathsf T}\) in the same normalized coordinate conventions. Thus the actual transport between the two instantaneous endpoint coordinates maps \(D(H_0^{1/2})\) onto itself, with equivalent graph norms.

## Marked radiation

On the flat expanding radiation solution, put \(t=r\eta\), \(\varpi=r/\sqrt3\), and let \(\omega_a\) be the full marked acoustic frequency. Its exact ratio is
\[
 \frac{\omega_a^2}{\varpi^2}
 =\frac{t^4+18}{(t^2+6)^2}
 =\frac13+\frac32\left(\frac{6}{t^2+6}-\frac23\right)^2 .
\]
It is positive at every nonzero mode. Relative to the fixed reference normalization, the instantaneous one is
\[
 D_\eta=\operatorname{diag}(d_\eta,d_\eta^{-1}),\qquad
 d_\eta=(\omega_a^2/\varpi^2)^{1/4}
       =1-\frac{3}{r^2\eta^2}+O(r^{-4}).
\]
Let \(T_\eta\) be the normalized chart to the curvature oscillator. In the notation \(P_\eta=T_\eta D_\eta^{-1}\), the marked transfer between instantaneous endpoint charts is \(P_{\eta_1}^{-1}R(\theta)P_{\eta_0}\), where \(R\) has complex phase \(e^{-i\theta}\), \(\theta=r(\eta_1-\eta_0)/\sqrt3\). The exact radiation chart gives
\[
 \alpha_T=i-\frac{2\sqrt3}{r\eta}+O(r^{-2}),\qquad
 \beta_T=-\frac{3i}{r^2\eta^2}+\frac{3\sqrt3}{r^3\eta^3}+O(r^{-4}).
\]
Its composition with \(D_\eta^{-1}\) has \(\beta_P=-3\sqrt3/(r^3\eta^3)+O(r^{-4})\). Consequently
\[
 \beta_{\rm inst}
 =-\frac{3i\sqrt3}{r^3}
        \left(\eta_1^{-3}e^{i\theta}-\eta_0^{-3}e^{-i\theta}\right)+O(r^{-4}).
\]
At a single positive slice the change \(D_\eta\) itself has creation amplitude of order \(r^{-2}\). Its energy-weighted sum diverges on the three-torus. The common energy form domain derived above pertains to transport between the instantaneous coordinates at both ends. This construction concerns stipulated linear oscillator blocks on compact positive-volume intervals. Deriving such a form for the full coupled marked constraint and quantizing its interactions remain open. [Canonical scalar curvature comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

## Replay

    python3 -B ch39-acoustic-energy-frame.py

The replay requires Python 3 and NumPy. The recorded run used NumPy 2.5.5. The scalar controls verify the exact positivity identity, the radiation endpoint formula and finite energy annuli. The two-component controls use noncommuting time-dependent symmetric potentials with distinct and repeated principal frequencies, then compare the normalized creation matrix and symplectic transfer under refinement. The modewise bounds and energy-domain conclusion follow from the analytic estimates.
