# Renormalized retarded trace kernel during a radiation pulse

Use the spatial continuum, the minimally coupled massless scalar and the incoming conformal plane-wave vacuum of the compact radiation-pulse experiment. In conformal time \(\eta>0\), vary \(a_\lambda=A\eta(1+\lambda u)\) with smooth real \(u\) compactly supported away from zero. The conformal potential variation is \(V=u''+2u'/\eta\). Extend \(V\) by zero to negative times. This experiment computes the first variation throughout the pulse as well as afterward. Fix the symmetric Hadamard subtraction
\[
 H(x,x')=\frac{\hbar}{8\pi^2}\left(\frac{U}{\sigma_{\rm g}}
                 +v_0\log(M^2\sigma_{\rm g})+\cdots\right)
\]
with positive scale \(M\), world function \(\sigma_{\rm g}\), Van Vleck factor \(U\), and \(v_0=-R/12\) at coincidence. Adopt the associated conserved stress trace prescription of the logarithmic radiation experiment.

For any fixed conformal time length \(T>0\), define the causal finite part by
\[
 (\mathcal K_T V)(\eta)=\int_0^\infty
   \frac{V(\eta-\tau)-V(\eta)\mathbf 1_{\tau<T}}{\tau}\,d\tau .
\]
Write \(F(\eta)=\left.\partial_\lambda(a_\lambda^2\langle\phi^2\rangle_\lambda)\right|_0\). Then
\[
 F=\frac{\hbar}{8\pi^2}\left[
   \mathcal K_T V+\left(\log(\sqrt2 M A\eta T)+\frac56\right)V\right].
 \tag{1}
\]
Changing \(T\) shifts the finite part by \(-\log(T_{\rm new}/T_{\rm old})V\) and cancels the shift of the explicit logarithm. After the pulse, \(V=0\), so (1) reduces to the post-pulse Stieltjes transform. The unperturbed renormalized Wick square vanishes in this prescription.

## Equal-time spatial splitting

Let \(r>0\) be the coordinate separation at common \(\eta\). The radial Fourier integral for the first-order state coefficient after multiplying by \(a_\lambda^2\) is
\[
 \frac{\hbar}{4\pi^2}\int_0^\infty V(\eta-\tau)K_r(\tau)\,d\tau,\qquad
 K_r(\tau)=\int_0^\infty\sin(2k\tau)\frac{\sin(kr)}{kr}\,dk
    =\frac1{2r}\log\frac{2\tau+r}{|2\tau-r|}.
\]
The kernel identity uses an Abel factor in \(k\) and the difference-of-cosines integral. For compact \(V\) the logarithmic singularity in \(\tau\) is integrable. One can pass the Abel limit against \(V\) by local integrability of the logarithms, and away from the singularity by uniform convergence. On \(0<\tau<T\), its integral against a constant is
\[
 \int_0^T K_r(\tau)d\tau
   =\frac12\left(1+\log(2T/r)\right)+o(1).
 \tag{2}
\]
Indeed set \(x=2\tau/r\). The primitive of \(\log((x+1)/|x-1|)\) with value zero at zero is \((x+1)\log(x+1)-(x-1)\log|x-1|\), which is \(2+2\log x+O(x^{-2})\) at infinity. For the difference \(V(\eta-\tau)-V(\eta)\mathbf 1_{\tau<T}\), the interval \(0<\tau<r\) gives \(O(r)\) using the bound \(C\tau\). For \(\tau\ge r\) the kernel is bounded by \(C/\tau\) and converges to \(1/(2\tau)\). The resulting convergence holds for the first two time derivatives as well, by replacing \(V\) by its derivatives in these estimates on compact time intervals.

The local geometry contributes
\[
 2\sigma_{\rm g}=a^2r^2+a^2\dot a^{\,2}r^4/12+O(r^6),
 \qquad
 a^2 U/\sigma_{\rm g}=2/r^2+\frac16\,a_{\eta\eta}/a+O(r^2).
\]
Here a dot denotes proper time. The second formula follows by inserting \(U=1+a^2 R_{\hat i\hat i}r^2/12+O(r^4)\) and using \(a^2 R_{\hat i\hat i}-\dot a^{\,2}=a_{\eta\eta}/a\). The logarithmic Hadamard term contributes \(-Q\log(Mar/\sqrt2)\) after multiplication by \(a^2\), with \(Q=a_{\eta\eta}/a\). Vary \(Q\) at \(a=A\eta\). Subtracting the resulting local \(V[1/6-\log(MA\eta r/\sqrt2)]\) from the term \(V[1+\log(2T/r)]\) in (2) gives the coefficient in (1).

To interchange the metric variation and coincidence, use a high-frequency local WKB subtraction in the exact mode integral. At large \(k\) the first two terms of the squared conformal mode are \(1/(2k)+Q/(4k^3)\). On a compact time interval the remainder is \(O(k^{-5})\), also after one parameter derivative and up to two fixed time derivatives. For this assertion, take the WKB recurrence to sufficiently high order in the smooth compact conformal potential. The phase derivatives from the exact approximation and its parameter derivative cost only fixed powers of \(k\), absorbed by the order of the recurrence. The residual controls the exact mode by the finite-interval transfer in the plane-wave frame, with exact incoming matching before the pulse. The local terms \(1/(2k)\) and \(Q/(4k^3)\) can be multiplied by a fixed infrared cutoff and dealt with at separated points. The remainder is integrable even after multiplication by \(k^2\). On \(0<k\le1\) the undivided conformal data and their parameter derivatives are \(O(k^{-1/2})\) on the compact time interval by the finite-interval equation. These estimates justify the variation of the renormalized square and two time derivatives.

## The trace and its contact terms

Write \(\Box_0=- (A^2\eta^2)^{-1}(\partial_\eta^2+2\eta^{-1}\partial_\eta)\) on homogeneous scalars, and use the trace prescription
\[
 \langle T^\mu{}_\mu\rangle
  =-\tfrac12\Box\langle\phi^2\rangle
    +\frac{\hbar}{4\pi^2}
       \left[\frac{\Box R}{120}
             +\frac{R_{abcd}R^{abcd}-R_{ab}R^{ab}}{720}
             +\frac{R^2}{288}\right].
\]
The radiation curvature has \(R=0\), and \(\delta R=6V/(A^2\eta^2)\). In proper time the remaining invariant is \(-12H^2(\dot H+H^2)\), with \(\dot H+2H^2=R/6\). At fixed conformal time, \(H_0=1/(A\eta^2)\) and \(\delta H=(\eta u'-u)/(A\eta^2)\). The renormalized retarded trace is therefore
\[
 \delta\langle T^\mu{}_\mu\rangle
 =-\frac12\Box_0\frac{F}{A^2\eta^2}
 +\frac{\hbar}{4\pi^2}\left[
     \frac1{120}\Box_0\frac{6V}{A^2\eta^2}
     +\frac{48(\eta u'-u)-12\eta^2 V}{720 A^4\eta^8}
   \right].
 \tag{3}
\]
The displayed convention fixes the coefficient of the local term \(\Box_0\delta R\). Changing \(M\) to \(e^sM\) changes (3) by \(-\hbar s\,\Box_0\delta R/(96\pi^2)\), in agreement with the fixed-scale trace shift. The nonlocal part has the retarded logarithm as its Fourier symbol. With the time convention \(e^{i\omega\eta}\), the symbol of \(\mathcal K_T\) for nonzero real \(\omega\) is
\[
 -\gamma_{\rm E}-\log(T|\omega|)
       -\frac{i\pi}{2}\operatorname{sgn}\omega .
\]
For example, integrate \([e^{-(s+i\omega)\tau}-e^{-\tau/T}]/\tau\) for \(s>0\), then add the real integral of \([e^{-\tau/T}-\mathbf1_{\tau<T}]/\tau=-\gamma_{\rm E}\) and send \(s\) to zero. The local coefficients in (1) and (3) retain their explicit time dependence in the radiation geometry. [Retarded vacuum polarization in the flat-space limit](https://arxiv.org/abs/gr-qc/0209075)

## Energy and pressure from the conserved trace

Define \(E=\delta(a_\lambda^4\rho_\lambda)\) and \(f=V/\eta^2\). Homogeneous conservation gives \((a_\lambda^4\rho_\lambda)'=-a_\lambda^4\mathcal H_\lambda T_\lambda\), where \(\mathcal H_\lambda=a_\lambda'/a_\lambda\) and \(T_\lambda=\langle T^\mu{}_\mu\rangle_\lambda\). The background trace is \(\hbar/(240\pi^2 A^4\eta^8)\). The linearization therefore contains both \(-A^4\eta^3\delta T\) and \(-A^4\eta^4(u'+4u/\eta)T_0\). Inserting (3) gives a total derivative. The incoming difference is zero, so
\[
 E=-\frac{F'}{2\eta}+\frac{F}{2\eta^2}
       +\frac{\hbar}{4\pi^2}
          \left[\frac{\eta f'+f}{20}+\frac{u'}{60\eta^3}\right].
 \tag{4}
\]
The first two terms integrate the Wick contribution directly. The \(\Box_0\delta R\) term contributes the derivative of \((\eta f'+f)/20\) after extracting \(\hbar/(4\pi^2)\). The remaining local trace term and the variation of \(a^4\mathcal H\) combine to \(V/(60\eta^3)-5u'/(60\eta^4)\), the derivative of \(u'/(60\eta^3)\). Thus \(\delta\rho=E/(A^4\eta^4)-4u\rho_0\) and the isotropic pressure is \(\delta p=(\delta T+\delta\rho)/3\). The background \(\rho_0\) can be taken from the same incoming reference. Equivalently its homogeneous conservation law determines it up to a fixed radiation constant.

## First induced late metric correction

The trace kernel gives a specific metric tail at first order in matter feedback. Consider the Einstein trace equation \(R=-\kappa(T_{\rm ext}+T_{\rm q})\) with classical radiation of zero trace. Compare variations about the same radiation geometry at fixed conformal time. Treat the trace variation \(\delta T_{\rm q}\) as first order in a formal loop parameter. Use a prescribed compact external trace variation such that the response at loop order zero is \(u\). At first loop order, with no independent external variation at that order, the correction \(w\) to \(u\) solves
\[
 w''+2w'/\eta=-\frac{\kappa A^2\eta^2}{6}\,\delta T_{\rm q}[u].
 \tag{5}
\]
This is an order-by-order response about the fixed background. Equation (5) uses the residual variation and does not assume that the unperturbed quantum trace on the exact radiation geometry is zero. Finite local trace variations evaluated on the compact \(u\), including a curvature-squared term counted at first loop order, do not contribute to the post-pulse forcing.

After the pulse the local terms in (3) vanish. Equations (3) and (5) then give the exact particular solution \(w=-\kappa F/(12A^2\eta^2)\), up to a linear combination of \(1\) and \(1/\eta\). Let \(n\) be the first nonzero moment of \(V\), and write it as \(\mu_n=\int s^n V(s)ds\). The right side of (5) is
\[
 -\frac{\kappa\hbar\,\mu_n(n+2)(n+3)}{96\pi^2 A^2}\,
       \eta^{-n-5}+O(\eta^{-n-6})
\]
after the pulse, using (3) or the post-pulse moment formula. Since \((\partial_\eta^2+2\eta^{-1}\partial_\eta)\eta^{-n-3}=(n+2)(n+3)\eta^{-n-5}\), direct integration gives
\[
 w(\eta)=c_0+\frac{c_1}{\eta}
       -\frac{\kappa\hbar\,\mu_n}{96\pi^2 A^2}\eta^{-n-3}
       +O(\eta^{-n-4}).
 \tag{6}
\]
The energy constraint fixes the constant part when the classical radiation normalization is prescribed. In the flat Einstein model \(3(a')^2=\kappa a^4\rho\). After the pulse the tree-level variation \(u\) vanishes, and no additional external stress enters. At first loop order, the variation of this equation is \(6A^2(w+\eta w')=\kappa(E+\Delta C_{\rm r})\), where \(\Delta C_{\rm r}\) is the change in the conserved classical radiation quantity \(a^4\rho_{\rm r}\) at that order. Equation (4) with \(u=0\) gives \(E=-F'/(2\eta)+F/(2\eta^2)\). Substitution verifies the constraint with \(c_0=\kappa\Delta C_{\rm r}/(6A^2)\). In particular \(c_0=0\) for fixed radiation normalization. The \(c_1/\eta\) contribution is the variation of the conformal-time origin. The coefficient of the forced decaying term is independent of both constants. The trace equation thus fixes an \(\eta^{-3}\) relative scale-factor tail when \(\mu_0\ne0\), or an \(\eta^{-6}\) or faster nonzero tail when \(\mu_0=0\). This determines the first feedback correction in the Einstein expansion. It leaves the full retarded equation, including its higher derivatives and stability, open.

## Replay

The replay checks the finite part against direct integration with equal-time spatial separation. It also checks the time-scale cancellation, the geometric variation, and the Einstein response coefficient. The scripts and proofs address the continuum scalar trace with the specified incoming state and stress prescription.

~~~sh
python3 -B ch39-radiation-conformal-retarded-kernel.py
~~~

[Post-pulse response and moment expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/2bb94baf20eaada6910290eee620568961dcf267/experiments/quantum-geometry/radiation-conformal-pulse-memory/README.md) · [Trace convention and Hadamard scale](https://github.com/the-omega-institute/trureturing-experiments/blob/f733b69fedfe000a84559106e7ffa9d176011084/experiments/quantum-geometry/radiation-log-endpoint-trace-correction/README.md)
