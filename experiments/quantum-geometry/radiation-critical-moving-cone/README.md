# Critical entrance exclusion by a moving outgoing-cone observable

In the actual two-standing radiation model, a possible zero-weak-source critical entrance has zero limiting norm in a full small reverse-outgoing angular cone at sufficiently large radius. We prove an operator-norm estimate that is uniform over all radii above the specified critical scale. The cone includes arbitrary transverse occupation, subject only to its angular restriction. The argument uses the exact reversed polynomial, the angular contraction toward its outgoing pole, and a moving radial cutoff. This provides a direct exclusion of the corresponding phase-space sector of the critical complement.

[Actual coupled coefficients](https://github.com/the-omega-institute/trureturing-experiments/issues/2503) · [Actual compensated critical outgoing packets](https://github.com/the-omega-institute/trureturing-experiments/blob/4f9e213020c59d34301d5b2dfe41389a808a84f5/experiments/quantum-geometry/radiation-coupled-critical-packets/README.md) · [Actual forward crossing and trace balance](https://github.com/the-omega-institute/trureturing-experiments/blob/61ad7893830954b3711822307831d559ea0ae9bc/experiments/quantum-geometry/radiation-coupled-all-target-closure/README.md) · [Critical record complement](https://github.com/the-omega-institute/trureturing-experiments/issues/2553)

## Actual scaled angular dynamics

Write \(h=t_{\rm terminal}-c>0\) and \(\epsilon=\sqrt h\), and work in the fixed critical canonical shear of the actual coupled model. The reverse clock of the critical complement is obtained from the analytic positive-drift clock. In the positive longitudinal position chart take any
\[
 R\ge Lh^{-3/4},\qquad
 \lambda=(\epsilon^2R^2)^{-1},\qquad
 \hbar=\epsilon\lambda,\qquad
 \omega=\lambda/\epsilon\le L^{-2}.
\]
Use \(x=RX,\ \eta=\epsilon RP,\ U=Q/\sqrt\lambda\), with \(U\) the original transverse canonical pair. These rescalings have semiclassical parameters \(\hbar\) for \((X,P)\) and \(\lambda\) for \(Q\). Define increasing reverse local time \(\tau=(c+h-t)/\hbar\). Dividing the exact reversed physical generator by \(\epsilon^2 R^4\) gives the generator \(H^w\) of \(i\hbar\partial_\tau\), because \(\hbar^2=(\epsilon^2R^4)^{-1}\). Here and below Weyl quantization in these variables uses the two indicated semiclassical parameters. All calculations are for the sign of the reversed polynomial.

In the positive-position angular variables
\[
 Y=P/X,\qquad Z=Q/X,\qquad X>0,
\]
the principal quartic of this exact scaled generator is
\[
 H_4=X^4F,\qquad
 F=f_{\epsilon,\omega}(\tau,Y)+Z^TB(\tau,\epsilon Y)Z
                               +\epsilon^2 E_4(\tau,Z).                  \tag{1}
\]
The pure transverse \(E_4\) is homogeneous of degree four. The first-mode parity selection rule makes every polynomial term even in \(Q\). The actual coefficients in the fixed critical shear give
\[
 f_{\epsilon,\omega}=aY^2-\kappa(1-\omega\tau)+O(\epsilon),\qquad
 a,\kappa>0 ,
\]
with all required fixed derivatives on bounded \(Y,\tau\) intervals. The transverse \(B\) is uniformly positive definite there, with all positive order \(Y\)-derivatives \(O(\epsilon)\) from its slope argument. These are the exact mixed degrees and signs of the previous coupled critical packet and high-radius coefficient analysis. On a fixed short local time interval, staying strictly postcritical, let \(\rho(\tau)>0\) denote the pure positive simple root of \(f_{\epsilon,\omega}\). Its derivative coefficient
\(g=f_Y(\tau,\rho)\) is uniformly separated from zero. The root and its fixed time derivatives are uniformly bounded since the underlying coefficients are smooth, the drift approaches the critical opening in the displayed scaling, and the interval is contained in \(\omega\tau<1/2\).

The lower mixed cubic has coefficients of order \(\epsilon\sqrt\lambda\) and degree \(X Q^2\), with its longitudinal slope dependence bounded on this chart. The lower scalar quadratic, linear, scalar constant and transverse quadratic terms have the respective factors \(\lambda,\ \epsilon\lambda^{3/2},\ \hbar^2,\ \epsilon^2\lambda\). For the cubic scaling, a physical term \(x\,U^2\) divided by \(\epsilon^2R^4\) gives \(R X Q^2/(\lambda\epsilon^2R^4)=\epsilon\sqrt\lambda XQ^2\). All these are the exact scales of the lower actual coefficients after Weyl ordering. The affine scalar addition in the positive-drift clock does not affect the Hamiltonian vector field.

For a real observable \(b\), write \(\{b,H\}_\epsilon\) for its Hamilton derivative with the ordinary longitudinal Poisson bracket and the transverse Poisson bracket multiplied by \(\lambda/\hbar=1/\epsilon\). For (1) one obtains exactly
\[
 \begin{split}
 \dot X&=X^3F_Y,\\
 \dot Y&=X^2(-4F+Z\cdot F_Z)
            =X^2(-4f_{\epsilon,\omega}-2Z^TBZ),\\
 \dot Z&=X^2(\epsilon^{-1}{\mathsf J}F_Z-F_YZ),
 \qquad {\mathsf J}=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
 \end{split}                                                            \tag{2}
\]
The cancellation of the pure transverse quartic from \(\dot Y\) follows from its fourth-degree Euler identity. Let \(d=Y-\rho(\tau)\) and \(I_B=Z^TBZ\). Differentiate \(I_B\) along this frozen field. The large \(1/\epsilon\) transverse rotation from \(B\) cancels exactly since \(2(BZ)^T{\mathsf J}(2BZ)=0\). The remaining frozen derivative is
\[
 X^2\left[-2F_Y I_B+
   I_{B,Y}(-4f_{\epsilon,\omega}-2I_B)
   +2\epsilon (BZ)^T{\mathsf J}\nabla_Z E_4\right].
\]
The last term is \(O(\epsilon X^2 |Z|^4)\); \(I_{B,Y}=O(\epsilon |Z|^2)\). The explicit time derivative contributes a bounded term on a bounded angular chart. The corresponding derivative of \(d^2\) is
\[
 -8X^2 d f_{\epsilon,\omega}-4X^2 d I_B-2d\rho' .
\]
For sufficiently small fixed \(|d|\) and \(|Z|\), \(d f_{\epsilon,\omega}\ge c d^2\), \(F_Y\ge c>0\). Use \(I_B\asymp |Z|^2\). A fixed \(K>0\), followed by sufficiently small angular widths, gives
\[
 E=d^2+K I_B,\qquad
 (\partial_\tau+\{\,\cdot\,,H_4\}_\epsilon)E
                                  \le -c_1 X^2 E+C_1 .                  \tag{3}
\]
For example with any fixed \(K>0\) first restrict \(|d|\) so the mixed term \(-4d I_B\) in magnitude is absorbed by half the negative \(-2KF_Y I_B\); the terms carrying \(\epsilon\) are then absorbed for sufficiently small \(\epsilon\). This fixes the angular neighborhood independently of \(h,R\).

The full scaled polynomial satisfies the same inequality there at sufficiently large fixed \(X\). Indeed the lower mixed cubic, which is quadratic in \(Q\), contributes to the transverse derivative of \(E\) at most \(C\sqrt\lambda X|Z|^2\), by the factor \(1/\epsilon\) in that bracket. Its longitudinal contributions have bound \(C\epsilon\sqrt\lambda X(|d|+1)|Z|^2\). These estimates follow from differentiating the exact homogeneous quadratic in \(Q\) with its bounded slope coefficient. They are absorbed by the \(X^2 E\) term. The other lower terms give bounded errors, because their degrees are at most two and their transverse coefficient is \(O(\epsilon^2\lambda)\). Their longitudinal derivatives perturb \(\dot X/X^3\) by \(O(X^{-1})\), uniformly in the chart, and preserve a positive lower bound at large fixed \(X\). Thus
\[
 (\partial_\tau+\{\,\cdot\,,H\}_\epsilon)E
      \le-c_2X^2 E+C_2,\qquad
 \{X^{-2},H\}_\epsilon\le -v_0                                    \tag{4}
\]
there for constants \(c_2,v_0>0\), independent of \(h,R\). The derivative identities and cancellations in (2) show that the frozen derivative of \(E\), together with every fixed angular derivative, has order-two phase-space symbol bounds uniformly. In particular the exact cancellation of the \(1/\epsilon\) term also holds after differentiation. This will be essential for the quantum estimate.

The reflected negative-position end uses the same variable \(|X|\) after the fixed canonical reflection of the longitudinal pair. The reflected mixed cubic sign has no effect on these estimates.

## A moving observable with nonnegative Hamilton derivative

Choose fixed \(0<e_a<e_b\) with \(\{E\le e_b\}\) compactly contained in the small angular neighborhood used in (4). Take a nonnegative, nonincreasing smooth cutoff \(a_{\rm ang}(E)\), equal to one on \(0\le E\le e_a\) and zero for \(E\ge e_b\). Increase the position threshold so that \(c_2 X^2 e_a>C_2\). Thus \((\partial_\tau+\{\,\cdot\,,H\}_\epsilon)E<0\) wherever the derivative of \(a_{\rm ang}\) is nonzero in the large-radius chart. Choose \(0<v_*<v_0\) and fixed sufficiently small \(0<\ell_a<\ell_b\). Require that \(X\ge \ell_b^{-1/2}\) be above the position threshold. Take a smooth nonnegative nonincreasing cutoff \(a_{\rm rad}(r)\), equal to one for \(0\le r\le\ell_a\) and zero for \(r\ge\ell_b\), with values at most one. Set
\[
 \beta(\tau,X,P,Q)
       =a_{\rm rad}(X^{-2}+v_*\tau)\,a_{\rm ang}(E(\tau,X,P,Q)),
 \qquad b=\beta^2 .                                                   \tag{5}
\]
Extend these symbols by zero outside the positive longitudinal chart. In particular their support in \(X\ge\ell_b^{-1/2}\) gives a smooth extension across \(X=0\). The angular extension is also smooth, since the cutoff is identically zero outside its retained small chart. On the support of the radial derivative and the angular cutoff,
\[
 (\partial_\tau+\{\,\cdot\,,H\}_\epsilon)
                 (X^{-2}+v_*\tau)\le -v_0+v_*<0.
\]
The angular derivative has the same favorable sign on its transition by (4). Differentiate the two nonnegative cutoff factors in (5). We obtain the **pointwise exact differential inequality**
\[
 \mathfrak m=\partial_\tau b+\{b,H\}_\epsilon\ge0.                      \tag{6}
\]
This holds everywhere in phase space, because outside the chart the symbols and their derivatives vanish. Choose \(\tau_1=\ell_b/v_*\), so that \(\beta(\tau_1)\equiv0\), including its entire unbounded-radius support. Decrease \(\ell_b\) if needed to guarantee the actual coefficient interval used above and \(\omega\tau_1<1/2\) uniformly. The physical terminal time of the reverse local evolution is then
\[
 t_1=c+h-\hbar\tau_1>c .
\]

The symbols \(\beta,b\) are bounded order-zero symbols supported in a fixed cone with \(X\) large, \(|P|,|Q|\le C X\). Each fixed phase-space derivative of order \(k\) is \(O(X^{-k})\), including uniformly bounded time derivatives as needed for (6). The radial cutoff has these bounds because \(X^{-2}\) has successive extra inverse powers. The angular variables have the corresponding homogeneous derivative bounds on this cone. The derivatives of the nonnegative symbol \(\mathfrak m\) of order \(k\) are \(O(X^{2-k})\), uniformly through the zero extensions. To see the uniformity in \(\epsilon\), use the exact rotation cancellation in (2), its differentiated identity and \(B_Y=O(\epsilon)\) in the angular contribution, and note that the lower mixed cubic factor \(\epsilon\sqrt\lambda\) absorbs the transverse bracket multiplier. Thus in particular the second and every higher fixed derivative of \(\mathfrak m\) are bounded by constants independent of \(h,R\).

## Uniform Weyl form bound

We explain the order of the quantization error. For Weyl quantization with parameters \(\hbar,\lambda\) in the two canonical pairs, coherent-state positive quantization (anti-Wick quantization) of a symbol is the Weyl operator with symbol convolved by a centered Gaussian with variances proportional to \(\hbar,\lambda\). This follows from the Gaussian coherent-state resolution of the identity and its elementary Wigner function. For a real symbol \(m\) whose second and higher fixed derivatives are uniformly bounded, Taylor's formula in each Gaussian variable, and cancellation of its first moment, give
\[
 \|\partial^\alpha(m-m*G_{\hbar,\lambda})\|_\infty
                \le C_\alpha(\hbar+\lambda)
\]
for every fixed \(\alpha\), using the uniform bounds through order \(|\alpha|+2\). We apply this also to order-two symbols, for which the second derivatives are bounded and the Gaussian convolution is well defined. The bounded-derivative Weyl operator estimate is uniform for \(\hbar,\lambda\le1\). One can obtain it directly by unitary dilation in each coordinate pair to ordinary parameter-one quantization, where derivatives of the rescaled symbol have the additional factors \(\sqrt\hbar,\sqrt\lambda\) and the same sup bounds. Since anti-Wick quantization of a nonnegative symbol is a nonnegative form on Schwartz functions, (6) therefore gives
\[
 \mathfrak m^w\ge -C(\hbar+\lambda)\,1 .
\]

The exact Weyl commutator with the full polynomial \(H\) has first term \(\{b,H\}_\epsilon^w\). Its only other terms have three phase derivatives on each factor, since the polynomial has degree four and only odd orders contribute to the commutator. After division by \(\hbar\), each cubic product of semiclassical parameters is bounded by
\[
 \max_{\text{three factors}}\frac{\lambda^3}{\hbar}
                            =\frac{\lambda^2}{\epsilon}\le C\epsilon .
\]
The associated symbols have order minus two with uniform bounded derivatives: the polynomial derivatives have order one, the phase derivatives of \(b\) have order minus three on its support, and the full scaled polynomial has uniformly bounded coefficients. Thus the Moyal error is bounded in operator norm by \(C\epsilon\). Combining it with (6), and using \(\lambda\le\epsilon/L^2\), proves the uniform quadratic-form bound
\[
 \partial_\tau b^w+\frac i\hbar[H^w,b^w]\ge -C\epsilon\,1 .           \tag{7}
\]
The sign agrees with the convention \(D=-i\partial\), since for \(H=P\) and \(b=X\) the commutator divided by \(-i\hbar\) gives \(+1\).

We will read this energy estimate as a norm of \(\beta^w\). Write \(T\) for the coherent-state isometry into phase-space \(L^2\), with the same two widths. For any \(v\), the coherent-state operator \(T^*M_\beta T\) satisfies
\[
 \|T^*M_\beta T v\|^2
           \le\|M_\beta T v\|^2
           =\langle v,T^*M_{\beta^2}T v\rangle.
\]
Both coherent-state operators and their Weyl versions differ by at most \(C(\hbar+\lambda)\) in norm, by the preceding Gaussian argument. Hence
\[
 \|\beta^w v\|^2\le
                 \langle v,b^w v\rangle+C\epsilon\|v\|^2 .          \tag{8}
\]
The bound is uniform, since the two bounded cutoff symbols have uniform bound on every fixed derivative. This argument gives the indicated comparison without assuming the Weyl observable \(b^w\) itself is positive.

## Shifted dual solution and the critical complement

For each fixed \(h,R\), take the actual reverse lower imaginary time shift of size \(\hbar\delta\) in \(\tau\), with \(\delta>0\) tending to zero. Its generator in \(i\hbar\partial_\tau\) has the form
\[
 H_\delta=C_\delta-i\hbar\delta D_\delta .
\]
Here \(C_\delta,D_\delta\) are the Hermitian real-symbol parts. The actual analytic positive drift gives the contraction and \(D_\delta\) a positive elliptic degree-four principal symbol at these fixed parameters, bounded below as a form by a positive constant times the squared usual oscillator weight, up to a fixed lower constant. The constants of this ellipticity can depend on \(h,R\). Analyticity gives
\(C_\delta-H^w=O_{h,R}(\delta^2)\) in polynomial coefficients. The positive-drift variational propagator in reverse time is \(U_\delta(\tau,s)\).

Fix a terminal test vector \(\psi\) and define the adjoint solution
\[
 w_\delta(\tau)=U_\delta(\tau_1,\tau)^*\psi .
\]
It satisfies, in the oscillator triple,
\[
 i\hbar\partial_\tau w_\delta=H_\delta^* w_\delta,
 \qquad w_\delta(\tau_1)=\psi .
\]
Indeed differentiation with respect to the source argument of \(U_\delta\) gives \(\partial_\tau U_\delta(\tau_1,\tau)=(i/\hbar)U_\delta(\tau_1,\tau)H_\delta(\tau)\); taking the adjoint gives the displayed sign. This is an anti-damped equation in increasing \(\tau\) with terminal data, so \(\|w_\delta(\tau)\|\le\|\psi\|\), and its exact norm derivative is
\[
 \partial_\tau\|w_\delta\|^2=2\delta\langle w_\delta,D_\delta w_\delta\rangle,
 \qquad
 2\delta\int_0^{\tau_1}\langle w_\delta,D_\delta w_\delta\rangle d\tau
                                                 \le\|\psi\|^2 .    \tag{9}
\]
This is also obtained directly by the reversed adjoint variational equation with dissipative sign in its own increasing time.

We retain the lower, rather than an absolute, bound for the damping contribution to the \(b^w\) energy. Since \(b\ge0\) and the full damping symbol \(d_\delta\) has positive elliptic principal part, \(2 d_\delta b\ge0\) at sufficiently high phase, uniformly for sufficiently small shifts at each fixed \(h,R\). The Weyl anticommutator \(D_\delta b^w+b^w D_\delta\) has this product as its leading symbol. Its remaining terms have order zero: the first-order terms cancel and the next two derivatives reduce the product order by four. At fixed \(h,R\), the Gaussian comparison of its real product symbol with positive quantization loses only an order-two symbol, because the second phase derivatives of a degree-four symbol have order two. On bounded phase one adds a fixed constant. Therefore on the oscillator graph form domain,
\[
 D_\delta b^w+b^w D_\delta
                                  \ge -C_{h,R}({\cal W}+1),          \tag{10}
\]
where \({\cal W}\) is any fixed elliptic positive order-two oscillator weight in this chart. For clarity, this Gaussian comparison uses Taylor's second-order remainder just as before, now with derivatives bounded by \(C_{h,R}\langle z\rangle^2\). Convolution preserves the corresponding order-two symbol estimates. Composing with \(({\cal W}+1)^{-1/2}\) on both sides gives a bounded order-zero operator, which proves the stated form loss. All these constants can depend on the two fixed scaling parameters. No uniform order-two bound as \(R\to\infty\) is needed from (10). The coefficient perturbation \(C_\delta-H^w\) contributes at most \(C_{h,R}\delta^2({\cal W}+1)\) in form magnitude to the commutator in (7), since its commutator with \(b^w\) has order two at these fixed parameters.

By ellipticity and (9),
\(\delta\int_0^{\tau_1}\|{\cal W}w_\delta\|^2d\tau\le C_{h,R}\|\psi\|^2\)
for sufficiently small shifts. Consequently
\[
 \delta\int_0^{\tau_1}
       \langle w_\delta,({\cal W}+1)w_\delta\rangle\,d\tau
                       \le C_{h,R}\sqrt\delta\,\|\psi\|^2 .          \tag{11}
\]
This also controls the smaller \(\delta^2\) coefficient perturbation.

The energy chain rule
\[
 \begin{split}
 \frac d{d\tau}\langle w_\delta,b^w w_\delta\rangle
 ={}&\langle w_\delta,
       (\partial_\tau b^w+(i/\hbar)[C_\delta,b^w])w_\delta\rangle\\
 &+\delta\langle w_\delta,
                  (D_\delta b^w+b^w D_\delta)w_\delta\rangle
 \end{split}                                                         \tag{12}
\]
holds in the variational form domain. In detail, the shifted solution is in \(L^2(D({\cal W}))\), with time derivative in the scale dual, and \(b^w\) and its time derivative are bounded on the corresponding scales at fixed parameters. These mapping properties follow from its order-zero symbol bounds and composition with the oscillator weight. Apply the ordinary Hilbert triple differentiation identity, or approximate by Hermite projections in those two dual norms. The order-two and order-four forms in (12) are then integrable. The plus sign on its damping term is from the terminal adjoint equation, consistently with (9).

Now integrate (12) from \(0\) to \(\tau_1\), using (7), (10), (11), and \(b^w(\tau_1)=0\). This gives
\[
 \langle w_\delta(0),b^w(0)w_\delta(0)\rangle
       \le \bigl(C\epsilon+o_{h,R}(1)\bigr)\|\psi\|^2 ,
                  \qquad \delta\downarrow0 .
\]
The only \(o_{h,R}(1)\) terms are the shift perturbations at the fixed parameters. From (8),
\[
 \limsup_{\delta\downarrow0}
             \|\beta^w(0)U_\delta(\tau_1,0)^*\psi\|
                                \le C\sqrt\epsilon\|\psi\| .
\]
The actual reverse shifted weak boundary is \(V(c+h,t_1)^*\) in physical Hilbert coordinates by adjoint time reversal and the sign of the common complex-time shift. This is the same fixed-parameter boundary used in the earlier outgoing packet analysis. The scaling is unitary on the physical Hilbert space. Write \({\cal T}_{h,R}\) for that unitary scaling and put
\[
 B_{h,R}={\cal T}_{h,R}^{-1}\beta^w(0){\cal T}_{h,R}.
\]
Weak Hilbert convergence, the boundedness and selfadjointness of \(\beta^w(0)\), and lower semicontinuity of norm now give
\[
             \|V(c+h,t_1)^* B_{h,R}\|\le C\sqrt\epsilon .
\]
For the critical bulk compression \(Q_c(t)\) the established propagation law at strictly postcritical times is \(Q_c(c+h)=V(c+h,t_1)Q_c(t_1)V(c+h,t_1)^*\), with \(0\le Q_c(t_1)\le1\). Hence
\[
 \boxed{\displaystyle
 \sup_{R\ge Lh^{-3/4}}
        \|Q_c(c+h)^{1/2}B_{h,R}\|\le C h^{1/4}.}                  \tag{13}
\]

This cutoff is equal to one at the symbol level throughout the smaller cone
\[
 X^{-2}\le\ell_a,\qquad
 (P/X-\rho(0))^2+K(Q/X)^TB(0,\epsilon P/X)(Q/X)\le e_a .
\]
In physical variables its transverse restriction is angular, in \(Q/X=U/(\epsilon x)\). The physical transverse action can grow arbitrarily large along this region as \(x\) grows. The smoothing estimate is independent of any transverse Hermite index projection. A possible actual critical entrance with its bulk compression bounded by \(Q_c(t)\) therefore has vanishing norm detected by this cutoff, with the operator rate in (13). The theorem holds separately at both signs of \(x\). Other angular sectors and smaller scales outside this cutoff remain relevant to deciding the entire critical complement.

## Replay

The replay consumes the pinned actual high-radius coefficient producer and its two underlying polynomial producers. It checks the quartic angular cancellation, the fast quadratic rotation cancellation, radial velocity and mixed semiclassical commutator scale with rational arithmetic. A finite Hermitian matrix fixture checks the terminal-adjoint norm and observable derivative signs in (9) and (12), using exactly representable integer complex entries.

The actual full-polynomial part of the replay includes the mixed cubic and all lower-degree coefficients. Each monomial of physical transverse degree \(m\), longitudinal degree \(j\), and longitudinal momentum exponent \(k\) has rescaling coefficient \(R^{m+j-4}\epsilon^{m+k-2}\) and angular degree \(m+j\). The replay evaluates its exact Hamiltonian angular field by homogeneity. It differentiates the actual pure root and transverse quadratic in local time as well. Its cutoff fixture uses a finite piecewise quintic with the same nonincreasing derivative sign in both arguments. The proof above uses smooth cutoffs.

Run the companion script using the corresponding sibling experiment directories, with explicit source paths available in an isolated replay environment.

```sh
python ch39-radiation-critical-moving-cone.py \
  --annular ../radiation-critical-high-radius-escape/ch39-radiation-critical-high-radius-escape.py \
  --two ../radiation-two-standing-drift/ch39-radiation-two-standing-drift.py \
  --critical ../radiation-coupled-critical-packets/ch39-radiation-coupled-critical-packets.py
```

The annular dependency is pinned at SHA-256 `7cf7e266bfaf4e2f979c6ef0e33738a236261592a3f0ddac1d33d91487fbc4b7`. All exact algebraic assertions passed. The actual coefficient samples use \(\epsilon=0.001,0.00025\), \(\omega=10^{-2},10^{-6}\), \(e_a=0.0002,\ e_b=0.0015,\ \ell_a=0.00005,\ \ell_b=0.0001,\ v_*=0.04\), and local times from \(0\) to \(\tau_1=0.0025\). The radii include \(X=100,125,500,10^5\), with slope offsets from \(-0.04\) to \(0.04\) and transverse normalized coordinates of magnitude at most \(0.02\sqrt2\). The 448 active angular transitions had maximal \(\dot E/(X^2E)<-0.08691\), and the 320 active radial transitions had maximal \(\dot\ell<-0.08585\). The sample moving derivative of \(b\) was nonnegative and the terminal cutoff zero in every sample. The analytic operator bounds establish (13).
