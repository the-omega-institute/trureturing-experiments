# Exact scalar-clock reflection intercept and its classical limit

For the reflecting scalar-clock quantization of the homogeneous charged radiation constraint, the incoming and outgoing free comparisons have an exact intercept sum. It is a multiplication operator in the conserved energy representation and is expressed through a digamma function and the extension phase. At high energy it recovers the classical intercept with a positive inverse-square quantum correction and an exponentially suppressed dependence on the extension.

## Comparing the free channel positions

Fix shear \(p\), \(C_s,D,\hbar>0\), and positive scalar charge \(J(E)=\sqrt{(E^2-p^2)/C_s}\) on \(E>|p|\). The generalized scalar-clock eigenmodes have past plane-wave components \(e^{-iEQ/\hbar}\) and \(r_\theta(E)e^{+iEQ/\hbar}\). The self-adjoint boundary condition is labeled by a phase \(\theta\) and the reflection amplitude has unit modulus. In the normalized volume-frequency convention,
\[
 r_\theta(E)=\frac{N_E}{\overline N_E}
                \frac{i e^{i\theta}-t}{1-i e^{i\theta}t},
 \quad
 N_E=\frac{\Gamma(1-i\lambda)}{\sqrt{2E}}
                       \left(\frac{\sqrt D}{\hbar}\right)^{i\lambda},
 \quad
 \lambda=\frac{2E}{\hbar},\quad t=e^{-\pi\lambda}.
\]
[Scalar-clock reflection](https://github.com/the-omega-institute/trureturing-experiments/blob/69ae92b145f15186668d9f3be41349adca4282ee/experiments/quantum-geometry/radiation-scalar-clock-reflection/README.md)

Use the free incoming and outgoing Fourier packets of the scalar-clock scattering comparison. In the incoming Fourier convention, multiplication by \(Q\) is represented on compactly supported smooth energy amplitudes by \(-i\hbar\partial_E\). In the outgoing convention it is represented by \(+i\hbar\partial_E\). The outgoing amplitude is \(r_\theta f\) if the incoming amplitude is \(f\). The free scalar-time multiplier is \(e^{iJ(E)\varphi/\hbar}\) in both channels. Consequently the two free position expressions, pulled back to the incoming amplitude space, are
\[
 Q_-(\varphi)f=(-i\hbar\partial_E+\varphi J'(E))f,
 \quad Q_+(\varphi)f=r_\theta^*(i\hbar\partial_E)r_\theta f
                                      -\varphi J'(E) f .
\]
For these compactly supported smooth vectors the formulas follow from Fourier integration by parts. The common intercept sum is independent of scalar time:
\[
 (Q_-(\varphi)+Q_+(\varphi))f=F_\theta(E)f,\qquad
 F_\theta(E)=-\hbar\,\operatorname{Im}\frac{r_\theta'(E)}{r_\theta(E)} .
 \tag{1}
\]
This is an identity for the two free comparison measurements pulled back by the scattering map. The individual half-line differentiation expressions have been used on a smooth core. The resulting real multiplication function defines a self-adjoint operator on its maximal multiplication domain.

## Reflection phase derivative

Write \(\psi(z)=\Gamma'(z)/\Gamma(z)\) for the digamma function, and put \(a=i e^{i\theta}\). Differentiating the explicit normalized coefficient yields
\[
 -\hbar\,\operatorname{Im}\left(\frac{N_E'}{N_E}
                  -\frac{\overline{N_E'}}{\overline N_E}\right)
      =4\left(\operatorname{Re}\psi(1-i\lambda)
                        -\log\frac{\sqrt D}{\hbar}\right).
\]
For the other factor \(R(t)=(a-t)/(1-at)\) direct differentiation gives
\[
 \frac{d\log R}{dt}=\frac{a^2-1}{(a-t)(1-at)}
      =\frac{2i\cos\theta}{1+2t\sin\theta+t^2}.
\]
Thus (1) has the exact real multiplier
\[
 F_\theta(E)=4\left(\operatorname{Re}\psi(1-i\lambda)
             -\log\frac{\sqrt D}{\hbar}\right)
        +\frac{4\pi t\cos\theta}{1+2t\sin\theta+t^2}.
 \tag{2}
\]
The expression uses a logarithmic derivative so no choice of a continuous branch of the reflection argument is needed.

For the classical expanding scalar-clock trajectory, let \(\varphi_\infty\) be its finite future scalar reading. The exact integral for the clock range gives
\[
 \varphi_\infty-\varphi(Q)
     =\frac{C_s J}{E}\log\frac{H_Q+E}{H_Q-E},
                \qquad H_Q=\sqrt{E^2+D e^Q}.
\]
At small volume, the logarithm equals \(2\log(2E/\sqrt D)-Q+O(e^Q)\). The reflected contracting comparator defined by reversing the sign of the volume-time velocity about the same reading \(\varphi_\infty\) has the opposite asymptotic slope. Since \(J'(E)=E/(C_sJ)\), the two classical free intercepts sum to
\[
                       F_{\rm cl}(E)=4\log(2E/\sqrt D).
\]
This comparison uses the classical expanding and reflected contracting branches and a common scalar reading at infinite volume.

The digamma expansion for large imaginary argument gives
\[
 \operatorname{Re}\psi(1-i\lambda)
            =\log\lambda+\frac1{12\lambda^2}+O(\lambda^{-4}).
\]
The boundary contribution in (2) has sharp phase supremum
\[
 \sup_{\theta}
 \left|\frac{4\pi t\cos\theta}{1+2t\sin\theta+t^2}\right|
                   =\frac{4\pi t}{1-t^2}.
\]
Indeed optimizing the square over \(\sin\theta\in[-1,1]\) gives the extremum \(\sin\theta=-2t/(1+t^2)\). The digamma expansion therefore proves
\[
 F_\theta(E)=4\log(2E/\sqrt D)+\frac{\hbar^2}{12E^2}
                 +O((\hbar/E)^4)+O(e^{-2\pi E/\hbar}),
                     \qquad E/\hbar\to\infty ,
\]
uniformly in the extension phase. In particular, differences between extension phases in this intercept measurement are exponentially small at high energy, whereas the first correction to the classical value is of order \(\hbar^2/E^2\). [NIST DLMF 5.11](https://dlmf.nist.gov/5.11)

## Threshold and extension dependence

At \(E\downarrow0\), which lies in the closure of the scalar-clock positive spectrum for \(p=0\), the normalized factor \(N_E/\overline N_E\) tends to one. The digamma real part tends to \(-\gamma\), where \(\gamma\) is Euler's constant. At the resonant phase \(\theta=-\pi/2\bmod 2\pi\), the Möbius factor \(R(t)\) is identically one, and the boundary term of (2) is zero. At every other fixed phase the limit is
\[
 \lim_{E\downarrow0}F_\theta(E)
   =-4\gamma-4\log(\sqrt D/\hbar)
                  +\frac{2\pi\cos\theta}{1+\sin\theta}.
\]
For the resonant phase the limit is the first two terms alone. [NIST DLMF 5.7](https://dlmf.nist.gov/5.7)

The limit is nonuniform near resonance. Set \(\theta=-\pi/2+\delta\) and \(b=2\pi E/\hbar\). The boundary term is exactly \(2\pi\sin\delta/(\cosh b-\cos\delta)\). As \(|\delta|+b\to0\), its leading expression away from the joint zero is \(4\pi\delta/(\delta^2+b^2)\), with the ratio tending to one when \(\delta\ne0\). The term is zero at \(\delta=0\) for each \(b>0\). Along \(\delta=b\), for example, it grows as \(2\pi/b\). This precisely distinguishes the high-energy uniform boundary insensitivity from the soft-charge resonance in the same model.

The result concerns the asymptotic free intercept observables after the scalar-clock scattering transformation. It gives the leading classical comparison for compact energy bands and a distinct expansion-dependent observable near zero shear and energy.

## Replay

The companion verifies the pinned scalar-clock reflection source, the derivative of the exact Möbius factor, the classical asymptotic clock range, the digamma expansion and the nonuniform threshold scaling.

~~~sh
python3 -B ch39-radiation-scalar-clock-reflection-intercept.py
~~~
