# Exact planar ADM trace obstruction on the four-standing escape rays

At the first four-standing quartic threshold, both mixed critical lines leave the smooth inversion-even trace domain of the exact planar marked-radiation constraint at large amplitude. This follows already from the exact density at one reflection point. The obstruction persists in an open phase-space cone about each oriented ray and at nearby clock readings. In particular, the escaping wells of the degree-four Weyl Hamiltonian eventually reach phase-space directions on which the exact constraint has no differentiable inversion-even trace.

## Trace at a reflection point

Write \(\theta\) for the periodic spatial coordinate and use the normalized planar shape \(u(\theta)\) and trace-free momentum \(p(\theta)\). The exact dimensionless equations are
\[
 {\cal R}=Xe^{-2u}\left(2u''-\tfrac72(u')^2\right),\qquad
 C=\sqrt X \left[p u'-\tfrac23(p+\widehat T)'\right],
 \qquad
 \widehat T^2=p^2-\tfrac32{\cal R}+R(e^{-2u}C^2/16),
\]
where primes differentiate in \(\theta\), \(\widehat T=T/\Pi_*\), and \(R(0)=9\) is the normalized radiation rest value. These equations use the exact pressure relation and no amplitude expansion. [Exact curved planar constraint](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

At \(\theta_*=0\) or \(\pi\), every smooth even standing profile has \(u'=p'=0\). An inversion-even trace that is differentiable there has \(\widehat T'=0\) at the same point, by periodic reflection symmetry. Hence \(C=0\), and the necessary condition becomes
\[
                    \widehat T(\theta_*)^2
            =9+p(\theta_*)^2-3X e^{-2u(\theta_*)} u''(\theta_*)\ge0 .
                    \tag{1}
\]
This condition concerns a differentiable trace in the specified symmetry sector. The argument at a reflection point makes no use of the existence theory for nondifferentiable traces.

## Exact critical directions

In the standing-wave variables put \(u=\sum_{n=1}^4A_n\cos(n\theta)\) and \(p=\sum_{n=1}^4(W_n+Xn^2 A_n/2)\cos(n\theta)\). In the certificate's first ray chart normalize \(A_1=1\). If the certified scaled chart has root \((s,R_2,\ldots,R_8)\), the raw coefficients are
\[
   X_c=s^4,\qquad (A_1,W_1,A_2,W_2,A_3,W_3,A_4,W_4)
        =(1,sR_2,R_3,sR_4,R_5,sR_6,R_7,sR_8).
\]
Spatial translation by \(\pi\) changes the signs of the odd \(A_n,W_n\) and produces the other line. It swaps the two reflection points. Negating a representative takes the opposite oriented end of the same line. [Certified four-standing rays](https://github.com/the-omega-institute/trureturing-experiments/blob/0de99302c4b011b3be837f3cced384707a6f667a/experiments/quantum-geometry/radiation-four-standing-threshold/README.md)

The exact interval replay, using the certified root box, gives the following rational inequalities for the two orientations of the first line. The quantities \(u_0,d_0,p_0\) are the values of \(u,u'',p\) at the indicated point before multiplying all amplitudes by a positive scalar \(a\).

| Representative | Reflection point | Upper bound on \(u_0\) | Lower bound on \(d_0\) | Upper bound on \(\lvert p_0\rvert\) | Amplitudes excluded |
|---|---|---:|---:|---:|---:|
| \(A_1=1\) | \(\pi\) | \(-0.89\) | \(0.0269\) | \(0.469\) | \(a\ge6\) |
| \(A_1=-1\) | \(0\) | \(-0.908\) | \(0.169\) | \(0.528\) | \(a\ge5\) |

In both rows \(X_c>0.002702\). For positive bounds \(b,d,p_*,X_*\) with \(u_0<-b\), \(d_0>d\), \(|p_0|<p_*\), \(X_c>X_*\), the right side of (1) is at most
\[
                   9+p_*^2 a^2-3X_*d\,a e^{2ba}.
\]
At the two stated lower amplitudes \(a_{\min}\), the degree-32 partial series for \(e^{2b a_{\min}}\) already makes this upper bound strictly negative. For \(a\ge a_{\min}\), \(e^{2ba}/a\) increases since \(2ba_{\min}>1\), and \(9/a^2+p_*^2\) decreases. Therefore the upper bound stays negative for every larger amplitude. Translation gives the same bounds with the reflection points interchanged on the second line.

All inequalities for \(X,u_0,d_0,p_0\) are strict. They extend to fixed angular neighborhoods of the four oriented rays and to an interval of \(X\) about \(X_c\), when each nearby raw vector is normalized by \(|A_1|=1\). The exact oscillator-to-amplitude map is invertible and continuous near this clock reading, so the same open conical exclusion holds in the physical oscillator quadratures.

## Consequence for the polynomial escape mechanism

In the degree-four Weyl model the precritical comparison packets are centered at \(K h^{-1}r\) in the physical quadratures, with \(h=c-t>0\), \(K>0\), and \(r\) one of the canonically normalized cubic-positive oriented rays. Their longitudinal position width is \(O(h^{-1/4})\), and each fixed transverse profile has bounded width. The packets thus have asymptotically all of their coherent-state mass in the corresponding open conical exclusion region. For the leading profiles this follows directly by applying the quadratic coherent-state moment about the center. The width contributes at most \(O(h^{-1/2})\) to that moment, whereas the squared distance to the boundary of the cone grows as \(h^{-2}\). Corrections tend to zero in Hilbert norm, and the exact Cook trajectories have norm difference \(O(h^{1/4})\) from the comparison packets. The contractive coherent-state transform transfers this localization to the exact polynomial trajectories. [Four-standing moving-well proof](https://github.com/the-omega-institute/trureturing-experiments/blob/11c0ddfffa55402204e9b38343c3971eabdf2c14/experiments/quantum-geometry/radiation-four-standing-incoming-loss/README.md)

The quartic, cubic and lower polynomials are Taylor and quantization data on the smooth reference chart. Equation (1) identifies where the exact planar classical chart ceases to supply a differentiable inversion-even trace along the escape mechanism. Extending the channel calculation to a quantum model of the exact constraint or of another physical branch would require an independent construction of that model and its dynamics.

## Replay

Run the standard-library verifier beside the pinned four-standing threshold and trace dependencies. It reconstructs the quartic, verifies the root enclosure, evaluates the exact intervals for both chosen reflection points, and checks the two exponential lower bounds with rational arithmetic. The resulting upper bounds on the necessary trace square at the two amplitudes are approximately \(-39.96\) and \(-44.16\).
