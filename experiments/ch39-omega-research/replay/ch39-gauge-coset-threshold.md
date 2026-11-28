# Broken SU(5) vectors on the native charge-two crossing branch

Use the native charge-two mass rule with $R=76$, its fourteen spectra, electroweak box and one-loop finite-momentum subtraction at $M_Z$. Add the broken generators of a real $\mathrm{SU}(5)$ vector adjoint. Use their nineteen charge-five shell heights $h_{5j}=\lambda_{5j}|\lambda_{5j}-c|$, where $c$ is the mean of the eighteen positive neutral eigenvalues on the same shell. Set $m_j^2=M_X^2+(76\kappa h_{5j})^2$ with common bare mass $M_X\ge0$. On $30.21< L=\log(Q/M_Z)<30.33$, every spectrum and electroweak input admits a unique crossing with inferred $\alpha_s(M_Z)\in[0.117,0.119]$ precisely when $M_X\ge M_*$. The worst spectrum is 58214 and
$$
 4.37762 < M_*/(10^{15}\,\mathrm{GeV}) < 4.37765 .
$$
Thus five is the smallest successful integer bare mass in units of $10^{15}$ GeV under this particular mass rule.

The full adjoint has index $(5,5,5)$ in unified normalization. Its unbroken zero-charge part has $(0,2,3)$. Subtracting gives $(5,3,2)$ for the conjugate pair of broken color–weak representations together. Each of the nineteen levels accordingly has $b=-(7/2)(5,3,2)$ in the massive-vector prescription. If $D=7\sum_j\Phi_V(m_j)/(2\pi)$ with reference subtraction, it adds $D$ to $F=A_1-A_2$ and $-D/2$ to $G=A_3-A_2$. It cancels exactly in $H=G+F/2$. The strictly positive vector kernel makes $D$ increasing with $L$ and strictly decreasing with $M_X$ for $Q>M_Z$. [Vector indices and magnetic shell](ch39-unit-seventy-five-crossing.py)

Write the gaps before adding the broken vectors as $F=T+f$, $G=1/\alpha_s-es+g$, with $T=e(3-8s)/5$. The [native branch bounds](ch39-gauge-native-charge-two.md) give $f_L>2.14$ and $g_L-5f_L/8>0.60$. The corrected $F$ remains strictly increasing on the whole scale interval. When a root exists, it moves to higher $L$ as $M_X$ increases. There the required inverse strong input is
$$
 I=es-T/2-(g+f/2).
$$
Since $g_L+f_L/2>0$, $I$ decreases as $M_X$ grows and the positive fitted $\alpha_s$ rises to its vector-decoupled value below $0.11839$.

For $M_X\ge4\times10^{15}$ GeV the scale faces enclose a root on every spectrum and input. On this entire range the fitted $\alpha_s$ is minimized at $(127.96,0.23125)$. Indeed the vector angular weight $w=(8-3u^2)/14$ gives $\int_0^1 w(1-u^2)\,du=37/105$. Using $2z/(1+z)\le2z$ in the log-scale derivative, with $z=Q^2(1-u^2)/(4m_j^2)$, yields
$$
 0<D_L\le \frac{7\cdot19}{2\pi}\frac{37}{210}\frac{Q^2}{M_X^2}<0.429.
$$
Thus $(g-D/2)_L-5(f+D)_L/8>0.60-9(0.429)/8>0$. Implicit differentiation gives the same input monotonicities as on the native branch. The weak inverse coupling stays positive by its native lower bound and the positive vector correction.

For each spectrum set the input to the minimizing corner and $\alpha_s=0.117$. First solve $H=0$ on the scale interval. It is strictly increasing there and independent of $M_X$. Then solve $T+f+D=0$ for $M_X$ at the enclosed scale. Spectrum 58214 gives the displayed bound and each other spectrum gives less than $4.30\times10^{15}$ GeV. Below the worst threshold, its corner either has no electroweak root on this branch or has a root at a lower $L$ than the $\alpha_s=0.117$ solution of $H=0$. At that root the inferred $I$ exceeds $1/0.117$. This establishes necessity even below the mass range used for input monotonicity. The result concerns the assigned charged-vector masses and subtraction scheme. A symmetry-breaking dynamics determining $M_X$ is open. [Fourteen charge-five shells and critical-mass certificates](ch39-gauge-coset-threshold.py)
