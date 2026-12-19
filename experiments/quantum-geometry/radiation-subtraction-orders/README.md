# A third matched mass subtraction and a fourth-order sign obstruction

Keep the flat tensor density and the high-positive-symbol contact convention of the matched two-subtraction calculation. [Matched two-subtraction inverse](https://github.com/the-omega-institute/trureturing-experiments/blob/5b214063e8a6a04048b07144ca57b0135a1040d1/experiments/quantum-geometry/radiation-mass-dependent-cutoff/README.md) Normalize the threshold weight at each positive \(s\) by \(f_s(a)=(1-a/s)_+^{5/2}\). For \(n\ge1\) use \(n\) matched subtractions with spacing \(B>0\), namely \(w_n=\sum_{j=0}^n(-1)^j\binom nj f_s(jB)\).

For three subtractions the exact representation is
\[
w_3(s)=\frac{15}{8s^3}\int_{[0,B]^3} {\bf1}_{u+v+r<s}
 (1-(u+v+r)/s)^{-1/2}\,du\,dv\,dr .
\]
The third weak derivative is locally integrable because \(f_s''\) is continuous at its threshold with a square-root zero. Three applications of the fundamental theorem for the corresponding absolutely continuous derivatives justify the cube formula. It is positive for all \(s>0\), equal to one below \(B\), and has leading coefficient \(c_3=15B^3/8\) at \(s^{-3}\).

Write \(d=u+v+r\). Tonelli and the substitution \(x=d/s\) give the exact moment constants.
\[
\begin{split}
 S_0&=\int_0^\infty w_3(s)\,ds
 =\frac52\int_{[0,B]^3} d^{-2}\,du\,dv\,dr
 =\frac{15}{2}B\log(4/3),\\
 S_1&=\int_0^\infty s w_3(s)\,ds
 =\frac{15}{4}\int_{[0,B]^3} d^{-1}\,du\,dv\,dr
 =\frac{15}{8}B^2(9\log 3-12\log 2).
\end{split}
\]
The two beta integrals are \(\int_0^1 x(1-x)^{-1/2}dx=4/3\) and \(\int_0^1(1-x)^{-1/2}dx=2\). For the three cube integrations take third primitives \(-d\log d\) and \(d^2\log d/2\), respectively, and the alternating sum at \(0,B,2B,3B\), interpreting the endpoint limits as zero.

For \(Q=1-\lambda z\int w_3/(z+s)\), positivity and the Stieltjes expression from the two-subtraction case classify every principal-sheet pole. The massless residue is one. For \(A=1-\lambda S_0\ge0\) there is no additional pole, and for \(A<0\) exactly one positive simple pole with negative residue. At criticality \(\lambda S_0=1\),
\[
zQ(z)=\lambda S_1-\lambda\int_0^\infty \frac{s^2 w_3(s)}{z+s}\,ds
=\lambda S_1-\lambda c_3\frac{\log(z/B)}{z}+O(|z|^{-1}).
\]
Subtracting \(c_3/(s+B)\) from \(s^2w_3(s)\) permits the same uniform large-circle estimate as the two-subtraction calculation. Hence \(F(z)=1/(zQ(z))=C+O(\log|z|/|z|)\) with \(C=1/(\lambda S_1)>0\). The upper-lip value is \(Q(-s+i0)=-\lambda S_1/s+O(\log s/s^2)\). It follows from the cut jump that \(\rho(s)\sim c_3/(\lambda S_1^2 s)\). Its weighted integral is finite, yet its total mass diverges logarithmically. The inverse dispersion formula consists of the massless atom and the continuum \(\int_0^\infty \rho(s)/(z+s)\,ds\), together with the contact \(C\) at equality or the isolated tachyonic term above equality. To derive it, subtract the poles and the appropriate contact and use the contour of the two-subtraction case. The large-circle residual is \(O(\log|z|/|z|)\) at equality. Near zero, \(w_3=1\) on \((0,B)\), so subtracting the massless pole leaves at most a logarithm. Both limiting arcs vanish in the Cauchy formula. Below or above equality there is no contact, and the continuum tail is of order \(s^{-3}\). The large-z expansion gives \(F(z)-C\sim c_3\log(z/B)/(\lambda S_1^2 z)\) on the positive real axis, consistent with the divergent total weight.

Every matched subtraction order \(n\ge4\) takes negative values. For \(n=4\) and \(s>4B\), the fourth derivative has strictly negative sign in the fourth-difference cube formula. For \(n=5\), use \(s=3B\):
\[
 w_5(3B)=1-5(2/3)^{5/2}+10(1/3)^{5/2}< -1/9 .
\]
The bound follows from \(\sqrt{2/3}>4/5\) and \(\sqrt{1/3}<3/5\). For \(n\ge6\), use \(s=2B\), where \(w_n(2B)=1-n/2^{5/2}<0\). Continuity gives an open negative interval in all cases. The cut density of the inverse is \(\lambda w_n/|Q|^2\) at every point in those intervals. Its sign rules out a nonnegative mass measure for this matched family, independently of the positions or multiplicities of its isolated poles.

Taken together with the two-subtraction result and the single-subtraction positive pole, the matched family permits a nonnegative retarded mass measure and nonnegative contact precisely at orders \(n=2,3\) and at or below the corresponding \(\lambda S_0=1\) thresholds. The critical third subtraction has a positive contact and a continuum with infinite mass. The critical two-subtraction contact is zero.

## Replay

Run the script from this directory.

    python3 ch39-radiation-subtraction-orders.py

The replay checks the two moments against their closed forms using two panel widths. It checks the positive critical contact and the leading logarithmic correction. The sign checks illustrate the higher-order witnesses at representative orders. The scope is the flat spin-two response with equally spaced squared mass thresholds and the contact fixed by \(K(+\infty)=0\).
