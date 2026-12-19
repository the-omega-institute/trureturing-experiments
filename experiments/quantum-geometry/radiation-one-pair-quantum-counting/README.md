# Quantum counting for one standing Fourier pair in the reciprocal areal model

The single standing Fourier pair of the logarithmic material areal Hamiltonian has reciprocal quantum eigenvalue count of order \((\log E)^{11/2}\) at high energy for every fixed pure Gaussian oscillator coherent normalization. The classical sublevel volume has order \((\log E)^5\). The quantum exponent includes coherent smoothing of the relative direction between configuration and momentum.

## Setup and classical estimates

Fix one strictly expanding reference reading, the positive material rest coefficient, the real means \(\bar q,\bar P\), and \(\hbar>0\). Retain one sine and cosine pair with normalized basis \(\cos x/\sqrt{\pi},\sin x/\sqrt{\pi}\). Let \(q^{\rm c},p^{\rm c}\in\mathbb R^2\) be the corresponding canonical coefficient vectors for the log-radius and momentum. For a configuration direction \(\theta\) write
\[
 q=\bar q+A\cos(x-\theta),\qquad
 P=\bar P+B\cos(x-\theta)+C\sin(x-\theta),\qquad
 A=|q^{\rm c}|/\sqrt{\pi}.
\]
The momentum components in the rotated coefficient frame are \(\sqrt{\pi}(B,C)\). Write \(R_0=R_*e^{\bar q}\). The exact positive energy \(H\) satisfies two-sided comparison with
\[
 \int e^q\,dx+\int e^{P/(R_*e^q)-q}\,dx+
                       \operatorname{TV}(P/(R_*e^q)-2q/3).
\]
For \(L=\log E\) the classical sublevel \(\Omega_L=\{H\le e^L\}\) is compact and obeys
\[
 A\le L+O(\log L),\qquad |B|\le C_0(1+A)L,\qquad |C|\le C_0 L .
                                                                    \tag{1}
\]
On the rescaled region where \(\alpha=A/L>0\) and \(t=B/(AL)>0\), the logarithmic energy exponent tends to
\[
               \max\left(\alpha,\frac{t}{R_0}e^{|C/L|/t-1}\right).
                                                                    \tag{2}
\]
This convergence is uniform on compact subsets of \(\alpha>0,\ t>0,\ C/L\in\mathbb R\). Indeed the proof uses the uniform crossing variable \(s=A\cos(x-\theta)\) and the exponential maximum of \((ts\pm C/L)e^{-s}/R_0\) on the two crossings. The positive \(t\) bound suppresses the negative \(s\) tail, and the positive \(s\) tail is uniformly bounded by a polynomial times \(e^{-s}\). The integral lower bound uses a fixed-length crossing interval in \(s\) of spatial measure at least a constant times \(1/A\). The variation term is bounded by a common polynomial in \(L\) times \(e^A\). These bounds yield uniformity with the same proof as the classical limit. [Classical phase volume](https://github.com/the-omega-institute/trureturing-experiments/blob/84e8cf4f21c695822e0c789538b16d204c5dc807/experiments/quantum-geometry/radiation-one-pair-phase-volume/README.md)

Define the reciprocal coherent operator on \(L^2(\mathbb R^2)\),
\[
 b=(1+H)^{-1},\qquad B=\operatorname{AW}_\hbar(b),\qquad K=B^{-1}-1 .
\]
Use any fixed pure Gaussian oscillator normalization obtained by a fixed linear canonical transformation. The associated Gaussian seed \(\varphi\) has norm one. Its Weyl translates \(\varphi_z\) satisfy the resolution of the identity with \(d\mu(z)=(2\pi\hbar)^{-2}dq^{\rm c}dp^{\rm c}\). The reciprocal operator is positive, injective and compact by the finite-mode reciprocal construction. Thus \(K\) has compact resolvent and its eigenvalue count \(N_K(E)\), with multiplicities, is the number of eigenvalues of \(B\) at least \((1+E)^{-1}\). [Reciprocal quantization](https://github.com/the-omega-institute/trureturing-experiments/blob/6a9350b4a37145fc26ba1f180a3faa0146b39dca/experiments/quantum-geometry/radiation-areal-reciprocal-quantization/README.md)

We prove there are positive constants \(c_1,c_2\) with
\[
        c_1(\log E)^{11/2}\le N_K(E)
                 \le c_2(\log E)^{11/2}
                       \qquad(E\text{ sufficiently large}).      \tag{3}
\]
Constants may depend on the fixed means, reading, \(\hbar\), and Gaussian covariance.

## Upper bound from the coherent lower symbol

The lower symbol of \(B\) is \(g(z)=\langle\varphi_z,B\varphi_z\rangle=(G*b)(z)\), where \(G\) is the fixed normalized overlap Gaussian. It obeys Gaussian tail bounds in all four coefficient coordinates. If \(\operatorname{dist}(z,\Omega_{2L})>C_3\sqrt L\), then
\[
 g(z)\le e^{-2L}+\int_{|w|>C_3\sqrt L}G(w)dw
                                    \le 2e^{-2L}
\]
for a sufficiently large \(C_3\) and all large \(L\). In fact \(b(w)\le e^{-2L}\) outside \(\Omega_{2L}\) and \(b\le1\) everywhere. Hence \(\{g\ge e^{-L}\}\) lies in the radius \(C_3\sqrt L\) tube of \(\Omega_{2L}\).

Here is a volume bound on that tube. For a point of \(\Omega_{2L}\) with \(A\le C_4\sqrt L\) for any fixed \(C_4\), equation (1) gives configuration radius \(O(\sqrt L)\) and momentum radius \(O(L^{3/2})\). Expanding both by \(O(\sqrt L)\) gives volume \(O(L^4)\). On the complementary part take \(C_4\) sufficiently large that the displaced configuration stays nonzero with angle change at most \(C_5\sqrt L/A\). Relative to its displaced configuration direction, the transverse momentum of a tube point is at most
\[
       C_6 L+C_6(1+A)L\frac{\sqrt L}{A}+C_6\sqrt L
                                                  =O(L^{3/2}).
\]
The parallel momentum is \(O(L^2)\), and the configuration radius is \(O(L)\), again by (1). Integrating configurations over that ball and both momentum components in this rotated rectangle bounds the remaining tube volume by \(O(L^{11/2})\). The fixed \(\sqrt{\pi}\) normalization factors are included in the constants. Thus
\[
                   \mu\{g\ge e^{-L}\}\le C_7(1+L)^{11/2}.
\]
For \(0<p\le1\), layer-cake integration gives \(\int g^p\,d\mu\le C_8 p^{-11/2}\), since
\[
 \int g^p\,d\mu=p\int_0^\infty e^{-pL}\mu\{g>e^{-L}\}\,dL .
\]
The concavity of \(x^p\) gives \(\langle\varphi_z,B^p\varphi_z\rangle\le g(z)^p\) by the spectral probability measure of the unit vector \(\varphi_z\). Integrating using the coherent resolution of identity and monotone convergence of the positive trace yields
\[
                         \operatorname{Tr}B^p\le C_8 p^{-11/2}.
\]
With \(p=1/\log(1+E)\), every eigenvalue of \(B\) at least \((1+E)^{-1}\) contributes at least \(e^{-1}\) to this trace. This proves the upper inequality in (3).

## Lower bound from separated angular momentum boxes

Write \(L=\log E\), large. Choose constants \(0<a_0<a_1\), \(0<d_0<d_1\) and \(c>0\) with the following property. In the coefficient coordinates rotated through any angle \(\theta\), let
\[
 \begin{aligned}
 Q_\theta&=\{q_\parallel^{\rm c}\in[a_0L,a_1L],\
                                      |q_\perp^{\rm c}|\le c\},\\
 P_\theta&=\{p_\parallel^{\rm c}\in[d_0L^2,d_1L^2],\
                                      |p_\perp^{\rm c}|\le cL\},\\
 \mathcal R_\theta&=Q_\theta\times P_\theta .
 \end{aligned}                                                       \tag{4}
\]
For every point of \(\mathcal R_\theta\), the configuration polar angle differs from \(\theta\) by \(O(1/L)\), so that \(A/L=q_\parallel^{\rm c}/(\sqrt\pi L)+O(L^{-2})\), \(B/L^2=p_\parallel^{\rm c}/(\sqrt\pi L^2)+O(L^{-2})\), and \(C/L=O(c)\), with constants independent of \(\theta\). More explicitly \(t=B/(AL)\) stays in a compact positive interval by taking \(d_0,d_1>0\). First choose \(a_0,a_1\) so that \(a_1/\sqrt\pi<1/2\). Then choose the \(d\)'s so that \(t/R_0\) stays below \(1/4\), and decrease \(c>0\) so that \(|C/L|/t\le1\). The expression in (2) then stays below a common \(\gamma<1\) with margin. The uniform convergence (2) gives, after possibly increasing \(\gamma<1\),
\[
                          H\le e^{\gamma L}
                             \quad\hbox{on every }\mathcal R_\theta
                                                                    \tag{5}
\]
for all large \(L\).

Choose a smaller momentum rectangle \(P_\theta^-\) whose parallel endpoints lie at fixed strictly interior fractions of \([d_0L^2,d_1L^2]\), and whose transverse half-width is \(cL/2\). Its distance from the complement of \(P_\theta\) is at least \(c_9 L\). Take \(J_L=\lfloor L/M\rfloor\) equally spaced directions, for a fixed large \(M\). The angular width of every \(P_\theta\) is \(O(L^{-1})\), and the distance between \(P_\theta\) and any other \(P_{\theta'}\) in this collection is at least \(c_{10}L\) when \(M\) is sufficiently large. This follows from the minimum radius \(d_0 L^2\) and the separation of their angular intervals by a constant times \(L^{-1}\). The rectangles are disjoint in sharp momentum space, and \(J_L\) is of order \(L\).

To increase the configuration range used by the quantum states, take a rectangle \(X_\theta\) with parallel interval strictly inside \([a_0L,a_1L]\) of length proportional to \(L\) and transverse interval \(|q_\perp^{\rm c}|\le\varepsilon\sqrt L\), with \(\varepsilon>0\) to be chosen small.

## A large subspace with sharp position and momentum concentration

Use the unitary Fourier transform with kernel \((2\pi\hbar)^{-1}e^{-ip\cdot x/\hbar}\) in two dimensions. Denote the sharp momentum projection of \(P_\theta^-\) by \(\Pi_\theta\) and the positive contraction
\[
                 T_\theta=\Pi_\theta 1_{X_\theta}\Pi_\theta .
\]
Its trace is \(|X_\theta||P_\theta^-|/(2\pi\hbar)^2\), of order \(L^{9/2}\). To justify this and the trace-square bound, use the operator \(1_{X_\theta}\Pi_\theta\), which is Hilbert–Schmidt by its finite constant Fourier projection density on the diagonal. The trace of the square of \(T_\theta\) equals the squared Hilbert–Schmidt norm of \(1_{X_\theta}\Pi_\theta 1_{X_\theta}\). Its exact expression is
\[
 \operatorname{Tr}T_\theta^2
  =\int_{X_\theta}\int_{X_\theta}
                         |\Pi_\theta(x,y)|^2\,dx\,dy.
\]
Rotate coordinates to the axes of the two rectangles, which preserves the Euclidean Fourier measure. If the momentum side lengths are \(\Delta p_1,\Delta p_2\), the Fourier kernel has modulus
\[
 |\Pi_\theta(x,y)|=
       \frac{|P_\theta^-|}{(2\pi\hbar)^2}
       \prod_{\nu=1}^2\left|\frac{\sin(\Delta p_\nu(x_\nu-y_\nu)/(2\hbar))}
                                      {\Delta p_\nu(x_\nu-y_\nu)/(2\hbar)}\right|.
\]
Restrict \(x\) to the central half of each side of \(X_\theta\), and \(y\) to \(|y_\nu-x_\nu|\le\hbar/\Delta p_\nu\). For large \(L\) the latter rectangle lies inside \(X_\theta\), because the products of position and momentum side lengths grow to infinity in both axes. The two sinc factors are bounded below by a fixed positive constant. Integrating on this subset yields
\[
   \operatorname{Tr}T_\theta^2\ge c_{11}\operatorname{Tr}T_\theta,
\]
with \(c_{11}>0\) uniform in \(\theta,L\).

The eigenvalues \(\lambda_i\) of this trace-class contraction lie in \([0,1]\). The contributions of \(\lambda_i<c_{11}/2\) to \(\sum_i\lambda_i^2\) are bounded by \((c_{11}/2)\sum_i\lambda_i\). Each remaining eigenvalue contributes at most one. It follows that the spectral subspace \(\mathcal S_\theta\) of \(T_\theta\) for eigenvalues at least \(c_{11}/2\) has dimension at least \((c_{11}/2)\operatorname{Tr}T_\theta\), hence order at least \(L^{9/2}\). Every vector in it is in the sharp momentum range of \(\Pi_\theta\) and satisfies
\[
           \int_{X_\theta}|\psi(x)|^2dx
                       \ge(c_{11}/2)\|\psi\|^2 .                \tag{6}
\]
The subspaces of distinct directions are orthogonal since their sharp momentum supports are disjoint.

## Coherent concentration and cross-patch leakage

Write \(\mathcal C\psi(z)=\langle\varphi_z,\psi\rangle\) with coherent measure \(d\mu\). The exact marginal identities for a normalized seed are the convolutions of the sharp position and momentum probabilities with the seed position and momentum probabilities, respectively. For the position marginal this follows by integrating the modulation parameter in \(\varphi_{q,p}(x)=e^{ip\cdot(x-q/2)/\hbar}\varphi(x-q)\) by Plancherel. The momentum marginal follows by Fourier transform and the same calculation. Explicitly, for any Borel sets \(Q,P\),
\[
 \begin{aligned}
 \int_{Q\times\mathbb R^2}|\mathcal C\psi|^2d\mu
     &=\int |\psi(x)|^2 (1_Q*|\varphi|_{\rm ref}^2)(x)dx,\\
 \int_{\mathbb R^2\times P}|\mathcal C\psi|^2d\mu
     &=\int |\widehat\psi(p)|^2 (1_P*|\widehat\varphi|_{\rm ref}^2)(p)dp .
 \end{aligned}
\]
Here reflection of the seed density denotes the corresponding convolution orientation. Both reflected densities are fixed positive nondegenerate Gaussians with Gaussian upper tails and lower bounds, possibly with fixed centers. Their covariance eigenvalues give estimates uniform in every rotation.

For any \(\psi\in\mathcal S_\theta\), its sharp momentum belongs to \(P_\theta^-\). The momentum marginal and distance to the complement of \(P_\theta\) therefore give
\[
 \int_{\mathbb R^2\times P_\theta^{\rm c}}|\mathcal C\psi|^2d\mu
                                             \le C_{12}e^{-c_{12}L^2}\|\psi\|^2 .
                                                                    \tag{7}
\]
On the other hand each \(x\in X_\theta\) is within distance \(\varepsilon\sqrt L+O(1)\) of a fixed-area subrectangle of \(Q_\theta\): take the same parallel coordinate within bounded distance and the transverse coordinate near zero. The parallel margin grows proportionally to \(L\). The Gaussian lower bound thus shows that
\[
                 (1_{Q_\theta}*|\varphi|_{\rm ref}^2)(x)
                      \ge c_{13}e^{-C_{13}(\varepsilon\sqrt L+1)^2}.
\]
Choose \(\delta>0\) with \(\gamma+\delta<1\), then choose the fixed \(\varepsilon>0\) sufficiently small in this estimate. Equations (6)–(7) and the position marginal imply, for large \(L\),
\[
          \int_{\mathcal R_\theta}|\mathcal C\psi|^2d\mu
                               \ge e^{-\delta L}\|\psi\|^2
                                  \qquad(\psi\in\mathcal S_\theta). \tag{8}
\]
For instance choose \(C_{13}\varepsilon^2<\delta/2\) so the constant and lower-order exponential factors are eventually absorbed, as is the leakage (7).

Now let \(\mathcal S=\bigoplus_\theta\mathcal S_\theta\) and write \(\psi=\sum_\theta\psi_\theta\) in the orthogonal decomposition. For each \(\theta\), the sharp momentum support of \(\psi-\psi_\theta\) is at distance at least \(c_{10}L\) from \(P_\theta\). The momentum marginal therefore bounds its coherent mass on \(\mathcal R_\theta\) by \(C_{14}e^{-c_{14}L^2}\|\psi-\psi_\theta\|^2\). Using the triangle inequality in the Hilbert direct sum of the coherent restrictions to the disjoint \(\mathcal R_\theta\)'s gives
\[
 \begin{split}
 \left(\sum_\theta\int_{\mathcal R_\theta}|\mathcal C\psi|^2d\mu\right)^{1/2}
 &\ge
 \left(\sum_\theta\int_{\mathcal R_\theta}|\mathcal C\psi_\theta|^2d\mu\right)^{1/2}
 -\left(C_{14} e^{-c_{14}L^2}
                \sum_\theta\|\psi-\psi_\theta\|^2\right)^{1/2}\\
 &\ge \left(e^{-\delta L/2}-
                   (C_{14}J_L)^{1/2}e^{-c_{14}L^2/2}\right)\|\psi\|.
 \end{split}
\]
The equality \(\sum_\theta\|\psi-\psi_\theta\|^2=(J_L-1)\|\psi\|^2\) uses sharp momentum orthogonality. The cross-patch error is negligible relative to the first exponential. By (5), the positive reciprocal symbol is at least \((1+e^{\gamma L})^{-1}\) on the disjoint rectangles. Thus for every \(\psi\in\mathcal S\),
\[
       \langle\psi,B\psi\rangle\ge
        \tfrac14 e^{-\delta L}(1+e^{\gamma L})^{-1}\|\psi\|^2
                                  \ge (1+e^L)^{-1}\|\psi\|^2
\]
for all sufficiently large \(L\). The last inequality follows from \(\delta+\gamma<1\). Compact positive operator min–max yields at least \(\dim\mathcal S\) eigenvalues of \(B\) above the required threshold. Since there are \(J_L\) of order \(L\) orthogonal subspaces each of dimension at least a constant times \(L^{9/2}\), this proves the lower bound in (3).

Together these estimates establish the two-sided logarithmic quantum counting exponent. They do not determine a leading quantum coefficient. The regime has one fixed standing sine-cosine pair, fixed \(\hbar>0\), fixed reference reading and fixed coherent covariance. The momentum separation and Gaussian overlap constants rely on this fixed coherent metric.

## Replay

The NumPy companion verifies the pinned classical phase-volume source and replay, the strict interior boxes, the angular momentum separation, the time-band trace-square certificate and the scaling of the resulting dimension lower bounds. With \(R_0=\hbar=1\), it takes parallel position endpoints \(0.4L,0.6L\), parallel momentum endpoints \(0.08L^2,0.10L^2\), transverse half-widths \(0.01,0.01L\), and \(\lfloor L/4\rfloor\) angular patches. The crossing exponent at the tested box corners is at most \(0.339\). The separations divided by \(L\) exceed \(1.99\) at \(L=512,1024,2048,4096\). The explicit trace-square lower ratios are between \(0.0707\) and \(0.0849\), while finite sinc-integral diagnostics give ratios increasing from \(0.6329\) to \(0.9656\). These checks illustrate the geometric and Gaussian estimates in the proof.

~~~sh
python3 -B ch39-radiation-one-pair-quantum-counting.py
~~~

Use `--classical` to specify the pinned classical manuscript when it is outside the sibling layout.
