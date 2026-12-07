# The heavy–light threshold has a unique nondegenerate split

For the positive two-species fixture from the zero-momentum cut, the heavy branch is strictly convex in the momentum radius. The light branch has negative radial curvature at \(r^2=85/16\). At every stationary heavy–light split the sum of their radial curvatures is strictly positive. This gives a unique nondegenerate threshold minimizer at each total momentum. [Zero-momentum mixed cut](https://github.com/the-omega-institute/trureturing-experiments/issues/1594)

## The two dispersions

For \(M^2=\left(\begin{smallmatrix}147&96\\96&121\end{smallmatrix}\right)/64\) and \(C=\operatorname{diag}(1/4,3/4)\), put
\[
 x=r^2,\qquad t=x-13/16,\qquad d=\sqrt{t^2+36},\qquad
 \lambda_{H,L}=\frac52+\frac{t}{2}\pm\frac d4,\qquad E_{H,L}=\sqrt{\lambda_{H,L}}.
\]
Primes on \(\lambda\) differentiate in \(x\). The first eigenvalue derivative is the expectation of \(C\), so \(\lambda'>0\) and \(\lambda-x\lambda'\) is the expectation of \(M^2\), also positive. The radial derivatives are
\[
 E'=\frac{r\lambda'}{\sqrt{\lambda}},\qquad
 E''=\frac{\lambda'(\lambda-x\lambda')+2x\lambda\lambda''}{\lambda^{3/2}} .
\]
Since \(\lambda_H''=9/d^3>0\), the heavy radial curvature is positive. At \(x=85/16\) the light quantities are \(\lambda_L=23/8\), \(\lambda_L'=7/20\), and \(\lambda_L''=-8/375\). The numerator of its radial curvature is \(-5687/19200\).

## Rational derivative bounds

Set \(u=(d+t)/6\), so \(t=3(u-1/u)\). The physical domain \(x\ge0\) lies in \(u>6/7\). Define
\[
 \begin{gathered}
 A=48u^2+13u-48,\qquad B=1+u^2,\qquad
 L=3u^2+10u-9,\qquad H=9u^2+10u-3,\\
 P=u^2+3,\qquad R=3u^2+1.
 \end{gathered}
\]
Then \(x=A/(16u)\), \(\lambda_L=L/(4u)\), \(\lambda_H=H/(4u)\), \(\lambda_L'=P/(4B)\), \(\lambda_H'=R/(4B)\) and \(\lambda_{H,L}''=\pm u^3/(3B^3)\). The following polynomial inequalities imply uniform derivative bounds.

| Positive polynomial | Range of \(u\) | Consequence on the physical domain |
|---|---|---|
| \(484LB^2-25AP^2\) | \(u\ge6/7\) | \(E_L'<11/20\) |
| \(4LB^6-A^2u^5\) | \(u\ge6/7\) | \(2x|\lambda_L''|/\sqrt{\lambda_L}<1/6\) |
| \(u N^2-256H^3B^6\), where \(N=48HRB^2-3AR^2B+8AHu^2\) | \(6/7\le u\le2\) | \(E_H''>1/6\) |

The first two rows follow by squaring and clearing positive denominators. In the third row \(N/(768uB^3)\) is the numerator of \(E_H''\) in the radial derivative formula. The heavy branch has positive curvature, so the squared comparison gives the stated strict lower bound. The light negative term in the second row gives \(E_L''>-1/6\) because its other term is positive.

All three polynomials have positive Bernstein coefficients on \([6/7,2]\). To reproduce this directly, let \(s_j\) be the ordinary power coefficients of \(p(6/7+v)\) and \(n=\deg p\). The Bernstein coefficient at index \(i\) on that interval is
\[
 \sum_{j=0}^i s_j(8/7)^j\frac{\binom{i}{j}}{\binom{n}{j}},
\]
using the identity for expanding \(v^j\) in the Bernstein basis on \([0,1]\). The replay gives exact lower bounds \(1604,192,14356724\) on the three coefficient minima respectively. The first two polynomials extend to \(u\ge 2\) because all coefficients of \(p(2+v)\) in ordinary powers are positive. Their minima are \(252\) and \(12\).

## Uniqueness and Hessian

For total momentum \(K\hat n\) with \(K>0\), the minimizing heavy momentum lies on the segment from \(0\) to \(K\hat n\). Orthogonal projection into the line and then onto the segment only reduce the two momentum magnitudes, and \(E_H,E_L\) are strictly increasing for positive radii. Write the split as heavy radius \(p\) and light radius \(q=K-p\). The derivative of \(E_H(p)+E_L(K-p)\) is negative at \(p=0\) and positive at \(p=K\). At every interior stationary point \(E_H'(p)=E_L'(q)\).

The heavy squared velocity at \(u=2\) is \(2873/8480>(11/20)^2\). Since the heavy velocity is strictly increasing and the light velocity is less than \(11/20\), the heavy radius at a stationary split has \(u<2\). The bounds then give \(E_H''(p)+E_L''(q)>0\). Every stationary zero of the derivative therefore crosses upward. Such zeros are isolated and cannot accumulate on the closed segment, by continuity, nonzero endpoint derivatives and strict crossing. The signs at the endpoints then imply exactly one stationary point and hence one minimizer.

The Hessian in the three heavy momentum components has longitudinal eigenvalue \(E_H''(p)+E_L''(q)>0\). Its repeated transverse eigenvalue is \(E_H'(p)/p+E_L'(q)/q>0\). At \(K=0\), both radii vanish at the unique minimum and the Hessian is the positive scalar \(E_H''(0)+E_L''(0)\) times the identity.

~~~sh
python3 threshold_convexity.py
~~~
