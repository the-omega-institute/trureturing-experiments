# The adjoint vacuum scale with a self-consistent unified coupling

Put a canonically normalized real adjoint background $vT$ in the one-loop model, where $T=\operatorname{diag}(-2,-2,-2,3,3)$ and $v\ge0$. With kinetic term $\operatorname{tr}(D_\mu\Sigma D^\mu\Sigma)$ and fundamental generator normalization $\operatorname{tr}(T^aT^b)=\delta^{ab}/2$, the commutator on a broken matrix unit has eigenvalue difference $5v$ in absolute value. Its bare mass is therefore $M=5g_Uv$. Use $g_U^2=4\pi/C$, where $C$ is the fitted common inverse coupling at the crossing. Retain the nineteen masses $m_j^2=M^2+(76\kappa h_{5j})^2$, the fourteen native spectra, the full electroweak input box, the measured strong interval and $30.21<L<30.33$. A single $v$ admits a self-consistent fit for every spectrum and every input exactly when $v\ge v_*$. In the stated normalization,
$$
 1.5008849<v_*/(10^{15}\,\mathrm{GeV})<1.5008851 .
$$
The saturating spectrum is 58214, with inputs $(127.96,0.23125)$ and $\alpha_s=0.117$. The same $v$ is used across the inputs, while each fit determines its own $g_U$ and $M$. Selecting $v$ from a scalar potential remains open. [Fixed-mass crossing and the fourteen spectra](ch39-gauge-coset-threshold.md)

**Eliminating the vector exposure.** Write $t=e(3-8s)/5$, $w=es$, $I=1/\alpha_s$. Before adding the broken vectors the three quantities $F=A_1-A_2$, $G=A_3-A_2$ and $A_2$ are respectively $t+f(L)$, $I-w+g(L)$ and $w+h(L)$. The vector contributes $D,-D/2,3D/2$ to them. At an electroweak root,
$$
 C=w+h-\tfrac32(t+f),\qquad V(M)=\frac{M}{5}\sqrt{\frac{C}{4\pi}} .
$$
Every self-consistent solution has $v=V(M)$. For $M\ge4\times10^{15}$ GeV there is a unique electroweak root for each spectrum and input. Let $m=\log(M/(10^{15}\,\mathrm{GeV}))$ and use primes for derivatives in $L$. The angular integrand of the subtracted exposure has $0<-D_m\le D_L<0.429$. Indeed the mass derivative multiplies the difference of the high- and reference-momentum log-scale responses by $M^2/m_j^2\le1$. The high response dominates the reference response. Define $k=h'-3f'/2$. Implicit differentiation at fixed input gives
$$
 L_m=\frac{-D_m}{f'+D_L},\qquad
 \frac{d\log V}{dm}=1+\frac{kL_m}{2C}>0.97 .
$$
The interval bound uses the whole scale interval on all fourteen spectra, where $36.34<C<37.30$ at these roots. Thus $V$ increases continuously to infinity. For $M<4\times10^{15}$ GeV the eliminated formula gives $C<40$ at every electroweak root and hence $V(M)<1.43\times10^{15}$ GeV whenever $C>0$.

**Locating the worst input.** Every spectrum other than 58214 fits the strong interval for the entire input box once $M\ge4.30\times10^{15}$ GeV. All spectra have $V(4.30\times10^{15}\,\mathrm{GeV})<1.482\times10^{15}$ GeV. It suffices to locate the largest critical $V$ on spectrum 58214 where the required $M$ exceeds that mass. As $M$ grows, the fitted strong coupling increases to its decoupled limit below the upper strong face. The lower face obeys $I=1/0.117$ and $I-w+t/2+g+f/2=0$. Put $J=g'+f'/2>0$ and let $p$ denote either electroweak input coordinate. At this face $L_p=(w_p-t_p/2)/J$. Multiplying the corresponding derivative of $\log V$ by the positive $(-D_m)J$ gives
$$
 t_p J+(f'+D_L)(w_p-t_p/2)
 +\frac{-D_m}{2C}\left[(w_p-3t_p/2)J+k(w_p-t_p/2)\right].
$$
For $p=e$ use $t_e=(3-8s)/5$, $w_e=s$. The expression is strictly positive. For $p=s$ divide by $e$, so that the corresponding derivatives are $-8/5,1$. The first two terms become $-8(g'-5f'/8-9D_L/8)/5$. Evaluating this combination directly gives an upper bound below $-0.40$ for the entire normalized expression. Increasing $e$ and decreasing $s$ towards the worst corner therefore increase the critical $V$. The fixed-mass input monotonicities ensure that a critical mass initially above $4.30\times10^{15}$ GeV stays above it along this path.

At the worst corner solve the vector-independent lower-face equation for $L$, followed by $t+f+D=0$ for $M$. There $C$ lies between $36.9288121$ and $36.9288123$. Substitution into $V(M)$ gives the claimed interval. This corner excludes every smaller $v$ because a successful mass there must reach its fixed-mass threshold and $V$ is increasing on that range. For every $v\ge v_*$ the unique mass on the increasing branch clears the respective strong threshold for each input and spectrum. The small-mass upper bound also excludes a second positive-coupling solution at such $v$. [Fourteen interval certificates and vacuum-scale enclosure](ch39-gauge-adjoint-vev.py)
