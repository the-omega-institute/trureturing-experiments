# A contact trace with an unbounded clock-preserving lapse

Use the flat planar marked radiation slice and its unique periodic viscosity trace. The trace has contact at the positive reflection point if \(w(0)=w_*(0)\), where \(w=\delta\cos\theta-y\) and \(w_*=\delta\cos\theta-\sqrt{9+\delta^2\cos^2\theta}\). Contact gives \(C^1\) regularity there, and the opposite reflection point is always \(C^1\).

At \(X=7,\delta=20\), there is a globally \(C^1\) periodic negative trace. Nonetheless the homogeneous expanding log-volume clock and material spatial gauge cannot be preserved with any bounded nonnegative lapse. We certify the contact by an explicit smooth subsolution and the lapse obstruction by the endpoint transport asymptotic.

## Global contact

For \(\lambda\ge1\) let \(z=\lambda^2-\lambda^{-1}\) and \(R(z)=12\lambda-3\lambda^{-2}\). The scaled constitutive Hamiltonian \(H_X(p)=R(Xp^2/36)\) satisfies
\[
        0\le H_X(p)-9\le\min(Xp^2/6,2\sqrt X|p|).
\]
The quadratic bound follows from \(R'(z)=6/\lambda\le6\). The derivative of \(H_X\) in \(|p|\) is \(2\sqrt X\sqrt z/\lambda\le2\sqrt X\), which gives the linear bound.

Write \(c=\cos\theta\), \(Y(c)=\sqrt{9+\delta^2c^2}\), \(D(c)=\delta(1-\delta c/Y(c))+L\), and consider the even smooth profile
\[
                 l=w_*-L(1-c).
\]
Its derivative has magnitude \(\sqrt{1-c^2}D(c)\), and its exact trace \(y=\delta c-l=Y(c)+L(1-c)\) is at least three. The gain in its squared trace above the barrier value is \((1-c)[2LY(c)+L^2(1-c)]\). For \(c<1\) the sufficient subsolution inequality, after dividing by \(1-c\), is
\[
 \min\left\{\frac{X(1+c)D(c)^2}{6},\
                  2\sqrt X\sqrt{\frac{1+c}{1-c}}D(c)\right\}
          \le 2LY(c)+L^2(1-c).
\]
At \(c=1\), the unscaled inequality holds with equality.

For \((\delta,L,X)=(20,15,7)\), an exact rational interval certificate on 32 equal subintervals of \([-1,1]\) verifies this inequality. On each \([a,b]\), \(D(c)\le D(a)\) by the monotonicity of \(c/Y(c)\). The lower bound of \(Y\) occurs at the point of minimum absolute \(c\). The polynomial factor \(1+c\) and the ratio \((1+c)/(1-c)\) are increasing. Upper bounds for the two left expressions use the right endpoints of these factors and the left endpoint bound on \(D\). The right expression uses the lower \(Y\) bound and \(1-b\). In the last cell, where the linear factor is singular at one, the quadratic expression alone suffices. The script verifies a positive normalized inequality margin greater than 26 using rational square-root enclosures.

It follows that \(l\) is a classical subsolution, and comparison places the unique viscosity solution between \(l\) and \(w_*\). They agree at \(\theta=0\), proving contact there. Reflection and the smooth open half-cycles then make \(w\) continuously differentiable on the circle.

## Lapse obstruction independent of the corner

For the material spatial gauge the compensating shift is minus the lapse times the normal label velocity. On \(0<\theta<\pi\), the volume rate requires \(q'=L_0-(a_T/k)q\), \(q=kN\), \(L_0=2ah>0\), \(a_T=2hy/3\), \(k=hX(-w')/(9\lambda)>0\). The flux \(q\) of a nonnegative lapse is nonnegative. At the opposite reflection point the local trace and constitutive law give \(k=\kappa s+O(s^3)\) and \(a_T=a_0+O(s^2)\), \(s=\pi-\theta\). This endpoint analysis depends only on the trace from the initial half-cycle minimum, so it applies with or without contact at zero. The exponent is
\[
       r=\frac{a_0}{\kappa}
        =\frac{2}{\sqrt{1+(2/3)Xt(1+t)}-1},
       \qquad t=\frac{\delta}{\sqrt{9+\delta^2}}.
\]
When \(Xt(1+t)>12\), one has \(0<r<1\). On any interior subinterval the nonnegative flux is strictly positive after integrating a strictly positive source. Variation of constants near \(\pi\) then gives \(q(s)\sim C s^r\) with \(C>0\). In particular \(N=q/k\sim (C/\kappa)s^{r-1}\) is unbounded. This argument applies to every nonnegative distributional solution of the lapse equation that is integrable on the circle, because \(kN\) is locally absolutely continuous there.

At \(X=7,\delta=20\), the rational enclosure verifies \(Xt(1+t)>13.7685>12\). Hence the lapse obstruction holds even on the certified contact trace. This is a separate necessary regularity test for the proposed time gauge on the fixed slice. Higher spatial trace differentiability and spacetime evolution remain open.

## Replay

    python3 -B ch39-radiation-contact-lapse.py

The standard-library script uses exact Fraction and integer square-root arithmetic. It independently checks a strict positive normalized inequality margin on all 32 intervals and verifies the endpoint threshold. No numerical half-cycle proposal or floating-point ODE solution enters the certificate.
