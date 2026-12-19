# Instantaneous ground energy subtraction in the charged cutoff

In the charged anisotropic scalar test-field model, subtracting the ground energy of each instantaneous oscillator leaves a positive mean excess and the original variance. First take the cutoff to infinity at fixed scaled time \(\tau=\Lambda t\), with the mean and variance divided by \(\Lambda^2\). As \(\tau\) then increases, the excess mean tends to zero at rate \(\tau^{-r}\) to leading order, while the variance tends to a positive constant. The two coefficients arise from the same conserved single-mode current.

## Uniform oscillator estimate

Use the previous anisotropic cutoff with \(0<\ell=2\delta<r=1-\delta\), \(C=\hbar L/J^2\), and unit scaled ball \(B^3\) in \((x,y)\in\mathbb R\times\mathbb R^2\). The radial coordinate \(u\) and direction \(\alpha\) satisfy \(x^2=\alpha u^{2\ell}\), \(|y|^2=(1-\alpha)u^{2r}\). At \(s=\log(\tau u)\), let
\[
 q^2(s)=\alpha e^{2\ell s}+(1-\alpha)e^{2rs}
      =x^2\tau^{2\ell}+|y|^2\tau^{2r}.
\]
Here and below a prime denotes an \(s\) derivative at fixed \(\alpha\). Let \(U\) be the unit-current solution of \(U''+q^2U=0\) with future positive WKB data. Put \(G=|U'|^2+q^2|U|^2\) and \(F=(U')^2+q^2 U^2\). The current gives \(|F|^2=G^2-q^2\) and \(G\ge q\).

Set \(p=q'/q\). The two positive exponential terms give \(\ell\le p\le r\), and all fixed-order derivatives of \(q\) are \(O(q)\) uniformly in direction. Indeed each derivative of \(q^2\) is bounded in modulus by a constant times \(q^2\), and the derivative rules for the square root give the corresponding relative estimates. For any positive \(f\), write \(R_f=(f^{-1/2})''/f^{-1/2}\). For sufficiently large \(q\), use
\[
 W=q+\frac{R_q}{2q},\qquad v=\frac{1}{\sqrt{2W}}e^{-i\int W\,ds}.
\]
Then \(W>0\), \(W-q=O(q^{-1})\) with the same bound on its first two derivatives, and \(R_W-R_q=O(q^{-2})\). The residual \(v''+q^2v=(q^2-W^2+R_W)v\) is \(O(q^{-2})v\). The two conjugate waves have current of modulus one, so variation of constants in their basis has coefficient norm \(O(q^{-3})\). The coefficient integral from \(s\) to infinity is \(O(q(s)^{-3})\), since \(q(s+h)\ge q(s)e^{\ell h}\). The phase difference between \(W\) and \(q\) is integrable at infinity. Choosing the constant phase of \(U\) to match \(v\) there gives \(U-v=O(q^{-7/2})\) and \(U'-v'=O(q^{-5/2})\), uniformly in direction.

Consequently the real and imaginary parts of \(e^{2i\int W}F\) are respectively \(O(q^{-1})\) and \(p/2+O(q^{-2})\). The wave \(v\) itself gives the expression
\[
 e^{2i\int W}(v'^2+q^2v^2)
     =\frac{q^2-W^2+(W'/2W)^2}{2W}+i\frac{W'}{2W},
\]
with error \(O(q^{-2})\) on replacing \(v\) by \(U\). The resulting estimates are
\[
 |F|^2=\frac{p^2}{4}+O(q^{-2}),
 \qquad G-q=\frac{p^2}{8q}+O(q^{-3}).
 \tag{1}
\]
For \(s\le0\), the past affine bounds give \(|U|\le C_1(1+|s|)\), \(|U'|\le C_1\), \(q^2\le e^{2\ell s}\). These bounds, continuity on bounded intervals and (1) imply globally \(|F|^2\le C_2\) and \(0\le G-q\le C_2\min(1,q^{-1})\).

## Mean excess and persistent variance

At finite cutoff each exact mode has instantaneous ground ratio \(Cw_n(t)\), where \(w_n=(V/L)\Omega_n\). Subtracting the sum of these numbers shifts the cutoff measurement by a scalar. Apply the same bounded-region and lattice argument as for the bare cutoff, using the convergence of \(w_n\) to \(q\). The limiting excess mean and variance per \(\Lambda^2\) are
\[
 M_{\rm ex}(\tau)=\frac{CL}{(2\pi)^3}\int_{B^3}(G-q)\,dx\,dy,
 \qquad
 V_{\rm ex}(\tau)=\frac{2C^2L}{(2\pi)^3}\int_{B^3}|F|^2\,dx\,dy.
 \tag{2}
\]
The weak Gaussian limit at each fixed positive \(\tau\) holds with the new exact vacuum center and the same variance. This is the finite-cutoff spectral law translated by the ground energy.

As \(\tau\to\infty\) at fixed \((x,y)\) with \(|y|>0\), \(q/\tau^r\to |y|\) and \(p\to r\). The functions \(|F|^2\) and \(\tau^r(G-q)\) are dominated by a constant and \(C_2/|y|\), respectively. Using cylindrical coordinates gives \(\int_{B^3}|y|^{-1}\,dx\,dy=\pi^2\). Dominated convergence now yields
\[
 \lim_{\tau\to\infty}\tau^r M_{\rm ex}(\tau)
     =\frac{CL}{(2\pi)^3}\frac{r^2\pi^2}{8},\qquad
 \lim_{\tau\to\infty}V_{\rm ex}(\tau)
     =\frac{2C^2L}{(2\pi)^3}\frac{r^2\pi}{3}.
 \tag{3}
\]
The subtraction uses the oscillator energy on this slicing. Local covariant stress renormalization requires a tensor prescription and additional geometric terms. [Hollands and Wald on conservation of the renormalized stress tensor](https://arxiv.org/abs/gr-qc/0404074)

## First angular corrections

Let \(d=r-\ell\), \(\epsilon=\tau^{-d}\), \(\rho=|y|\), \(a=\epsilon |x|\), and \(R=\sqrt{1-x^2}\). Then \(q=\tau^r\sqrt{\rho^2+a^2}\) and \(p=r-dA\), where \(A=a^2/(\rho^2+a^2)\).

The integrated remainder in the \(|F|^2\) expansion is \(O(\tau^{-2r}(1+\log\tau))\). Integrate the bound \(C_3\min(1,q^{-2})\) against \(2\pi\rho\,d\rho\,dx\) with \(q\ge\tau^r\rho\). The exact integrals at each \(x\) are
\[
 \int_0^R A\rho\,d\rho=\frac{a^2}{2}\log(1+R^2/a^2),
 \qquad
 \int_0^R A^2\rho\,d\rho=\frac{a^2R^2}{2(a^2+R^2)}.
\]
Thus \(\int_{B^3}A=(4\pi/3)\epsilon^2\log(1/\epsilon)+O(\epsilon^2)\). To see the error bound, write \(\log(1+R^2/a^2)=2\log(1/\epsilon)+\log[(R^2+\epsilon^2x^2)/x^2]\). After multiplication by \(x^2\), the last term is dominated in absolute value by an integrable function of \(x\). The \(A^2\) integral is \(O(\epsilon^2)\). Since \(r>d\), the first approach term for the unprefactored variance is
\[
 \int_{B^3}|F|^2=\frac{r^2\pi}{3}
        -\frac{2\pi r d}{3}\epsilon^2\log(1/\epsilon)+O(\epsilon^2).
 \tag{4}
\]

In the mean integral the difference from replacing \(G-q\) by \(p^2/(8q)\), after multiplication by \(\tau^r\), is \(O(\tau^{-r})\). For \(q\le1\) use the bound \(C_3/q\) and \(\rho\le\tau^{-r}\). For \(q>1\) use \(C_3 q^{-3}\), split at \(\rho=\tau^{-r}\), and use \(q\ge\tau^r\rho\) on the outer region. For the leading expression substitute \(z=\sqrt{\rho^2+a^2}\) to integrate \(\rho p^2/\sqrt{\rho^2+a^2}\). Its primitive in \(z\) is
\[
 r^2 z+2rd\frac{a^2}{z}-\frac{d^2}{3}\frac{a^4}{z^3}.
\]
At the upper endpoint, it equals \(r^2R+O(a^2/R)\). The error is integrable in \(x\) and of order \(\epsilon^2\). The lower endpoint contributes \(a(r^2+2rd-d^2/3)\), with the value zero at \(a=0\) by continuity. It follows that
\[
 \tau^r\int_{B^3}(G-q)=\frac{r^2\pi^2}{8}
       -\frac{\pi}{4}(r^2+2rd-d^2/3)\epsilon+o(\epsilon).
 \tag{5}
\]
The leading terms (3) and corrections (4)–(5) refer to the scaled profile after the cutoff limit. They leave the time-smeared stress law and semiclassical gravitational response open.

## Replay

The companion loads the immutable cutoff input from the neighboring experiment directory and checks the finite fixtures used for this calculation. [Pinned cutoff source](https://github.com/the-omega-institute/trureturing-experiments/blob/8cb3b9d189f494154dc34ccaec9d69d13bddf89a/experiments/quantum-geometry/radiation-charged-anisotropic-stress-cutoff/README.md)

~~~sh
python3 -B ch39-radiation-charged-instantaneous-subtraction.py
~~~
