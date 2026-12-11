# Intermediate mixed-radius Lorentz certificate

Run the standalone Python 3 script with the standard library.

    python3 -IB ch39-intermediate-mixed-radius-limit.py

The script returns exact fractions and rational endpoints. The determinant
identity and segment argument below give the global and limiting statements.

## Model and scope

Use orthonormal axial and transverse directions \(e,j\), filters \(0\le a,b<1\),
and \(t=(a+b)/(1+ab)\). Write \(k=2t/(1+t^2)\), \(h=(1-t^2)/(1+t^2)>0\),
\(h^2=1-k^2\), \(x=ze+u\) with \(u\perp e\), and \(d=1+kz\).
Here \(0<k<1\) and \(0<B<A<1\). The normalized physical map is
\(F(x)=((z+k)e+hu)/d\). Define \(M(A,B)\) to be the greatest unsquared
physical secant gain at the two prescribed radii.

- The frozen mixed theorem ([#43369](https://github.com/the-omega-institute/trureturing/pull/43369)) gives attainment for each \(0\le B<A\le1\)
  and identifies \(M(A,B)^2\) with the signed meridian quotient maximum.
- The frozen equal-radius theorem ([#43344](https://github.com/the-omega-institute/trureturing/pull/43344)) gives the least bound
  \(C(A)=h/(1-kA)\) for \(A>0\), with strict inequality on distinct
  chords for \(k>0\). The other south-pole derivative gain is
  \(R(A)=h^2/(1-kA)^2\) in the inward axial direction.
- The analytic certificate below gives the intermediate-branch one-sided
  limit \(\lim_{B\uparrow A}M(A,B)\). The finite witnesses bound individual
  positive-gap maxima from below.

## Certificate for the global Jacobian maximum

In the axial and meridian directions the Jacobian is \(h/d^2\) times
\(\begin{pmatrix}h&0\\-k\|u\|&d\end{pmatrix}\). The perpendicular
multiplier after this scaling is \(d\), which the largest meridian
singular value dominates by applying the meridian matrix to \((0,1)\).
Let \(G\) be the meridian Gram matrix before scaling. At fixed \(z\) its
determinant is \(h^2d^2\), and its trace grows strictly with \(\|u\|^2\).
The larger eigenvalue therefore grows strictly with \(\|u\|^2\).
Every interior point has smaller Jacobian norm than a point at the same
height on the sphere. On the sphere the trace is \(2d-c\), where
\(c=k^2(1-A^2)\).

Let \(q=(1+\sqrt{1-8k^2/9})/2\) and \(d_*=q(1-A^2)\).
Both fixtures satisfy \(1-kA<d_*<1+kA\) and \(d_*>2c/3\), so the
candidate is at a latitude with \(\|u\|>0\). This is the intermediate
branch. At \(d_*\) the eigenvalues are \(d_*-c/3\) and \(d_*-2c/3\).
Indeed \(q(1-q)=2k^2/9\) implies
\(h^2=(1-\beta)(1-2\beta)\) for \(\beta=c/(3d_*)\), and these
eigenvalues have the stated trace and determinant.

Set \(\alpha=(1-\beta)/d_*^3\) and \(T=d/d_*>0\). The exact determinant
identity on the sphere is

\[
\begin{aligned}
\det(\alpha d^4 I-G) &=
 d^2(1-\beta)(T-1)^2\,Q(T),\\
Q(T) &=(1-\beta)T^4+2(1-\beta)T^3+3(1-\beta)T^2
 +(2-4\beta)T+1-2\beta.
\end{aligned}
\]

To verify it, expand the determinant using the trace and determinant of
\(G\), then divide by \(d^2(1-\beta)\). The polynomial before factoring is
\((1-\beta)T^6-2T^3+3\beta T^2+1-2\beta\).
All coefficients of \(Q\) are positive since \(0<\beta<1/2\).
At \(d=d_*\) the matrix \(\alpha d^4 I-G\) has eigenvalues \(0\) and
\(c/3>0\). On each side of \(d_*\) it is positive definite nearby by
continuity and positivity of the determinant. Within each side it stays
positive definite because its eigenvalues cannot cross zero. This
proves the unique maximizing denominator \(d_*\) on the sphere and gives
the maximum over the whole ball.

\[
L(A)^2=\max_{\|x\|\le A}\|DF(x)\|_{\rm op}^2
       =h^2\alpha=\frac{h^2(d_*-c/3)}{d_*^4}.
\]

Both pole gains are strictly smaller by the same positive-definite
comparison at \(d=1-kA\).

## Why the maximum is the one-sided mixed limit

Integrate \(DF\) along a chord from an outer to an inner point.
For \(0\le s\le1\) the segment radius is at most
\(A-s(A-B)\). Every point except the outer endpoint lies in the open
ball of radius \(A\), where the derivative norm is strictly below
\(L(A)\). Attainment in the frozen mixed theorem gives \(M(A,B)<L(A)\).
If \(r=(A+B)/2\), bounding the first half of the segment by the ball
maximum \(L(A)\) and the second half by \(L(r)\) gives
\(M(A,B)\le (L(A)+L(r))/2\). Here \(L(r)\) means the ball Jacobian
maximum, with the displayed closed form at the intermediate radii used
by the replay.

For the reverse bound, fix a maximizing outer point and a top right
singular direction \(v\) with \(x\cdot v<0\). At \(d_*\) the height is
negative and the off-diagonal entry of \(G\) is negative. Since the
larger eigenvalue exceeds both diagonal entries, one can orient \(v\)
with positive axial and negative outward transverse component.
The map \(s\mapsto \|x+sv\|\) then strictly decreases from \(A\) for small
positive \(s\), so these chords cover every \(B\) sufficiently close to
\(A\) from below. Cross multiplication gives
\(F(x+sv)-F(x)=s\,d(x)DF(x)v/d(x+sv)\). Dividing by \(s\|v\|\)
and sending \(B\uparrow A\) gives \(L(A)\). This argument covers
the full approach in \(B\).

## Arithmetic fixtures

1. **Rational squared maximum.** Use \(k=2/3\), \(h^2=5/9\), and
   \(A=1/3\). These gains are physical with \(a=(3-\sqrt5)/2,\ b=0\).
   The switches are \(1/4,1/2\). The maximizing point is
   \(z_*=-17/54,\ u_*=\sqrt{35}/54\), and \(d_*=64/81\).
   The squared limit and comparison values are
   \(L^2=492075/524288>C^2=45/49>R^2=2025/2401\).
   The norm is between \(0.968792329\) and \(0.968792330\).
   With transverse coordinates expressed in units of \(u_*\),
   the maximizing point is \(x=(z_*,1)\) and a leading inward vector
   is \(v=(1,-108/7)\). The metric is
   \(\operatorname{diag}(1,35/2916)\), giving \(x\cdot v=-1/2\)
   and \(\|v\|^2=27/7\).
   For integer \(n\ge8\), \(y_n=x+v/n\) has
   \(B_n^2=1/9-1/n+27/(7n^2)\) strictly increasing to \(A^2\).
   Its squared gain is exactly
   \(W_n^2=L^2[32n/(32n+27)]^2\). Thus
   \(W_n^2\le M(A,B_n)^2<L^2\) and
   \(0<L^2-W_n^2<2kL^2/(nd_*)\).

2. **R159's rational filter parameters.** Use \(a=1/4,\ b=1/11\),
   \(k=3/5,\ h=4/5,\ A=1/3\). Now \(C=R=1\) and
   \(d_*=4(5+\sqrt{17})/45\). Integer square-root isolation followed
   by rational interval arithmetic gives
   \(1.042226651<L^2<1.042226652\) and
   \(1.020895024<L<1.020895025\).
   For \(B=5/16\), \(\delta=1/48\), the witness squared gain is
   \(540929344/531406125\). The frozen quotient and the normalized
   matrix congruence give the same witness value.
   The segment bound at \(r=31/96\) gives
   \(540929344/531406125\le M(A,5/16)^2
     <4121409834028076041/4000000000000000000<L^2\).
   The original R159 direction has limiting squared gain
   \(21776/21609<L^2\), with the \(n=120\) witness reproduced
   separately by the replay.

## Source intervals

- R159 slot 7 result, lines 10–29 and 39–56 for the claim, limit derivation
  and witnesses, and lines 78–83 for its original exact replay.
- Pinned D5 source `QuaternionBlochMixedRadius.lean`, lines 40–67
  for denominator positivity and the distance formula, 288–311 for the
  signed meridian quotient, 381–399 for realization, and 561–576 for #43369.
- Pinned D5 source `QuaternionBlochNoncentral.lean`, lines 422–430 for the
  model, 471–492 for parameter conditions, 506–511 for physical
  normalization, 621–623 for the definition of secant bound, and 803–820
  for #43344.
- The archived #3183 lab fixture covers its own fixed unequal-radius
  pair. The fixture and its certified maximum appear in
  `unequal-radius-maximizer.md`, lines 60–118.
