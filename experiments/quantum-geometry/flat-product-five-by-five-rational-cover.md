# A rational interval certificate for the five-by-five leading sum

Let \(C\) be real symmetric PSD on \(\mathbb R^5\otimes\mathbb R^5\) with
\((x\otimes y)^TC(x\otimes y)\le\|x\|^2\|y\|^2\) for all real \(x,y\).
The sum \(p_5(C)\) of its five largest eigenvalues with multiplicity has
attained maximum \(19\le M<951029/50000\). The feasible set is closed
and bounded because \(0\le C_{ii}\le1\) and \(|C_{ij}|^2\le C_{ii}C_{jj}\).
A positive cap \(B\) scales both bounds by \(B\). At unit cap the
subclass \(\lambda_1(C)\ge4\) has maximum 19.

## Pinned premises

Use the original-Gram compression, weighted PSD completion, and
signed-octonion witness of #2722 at merge
2e36e29900584b392388654c6b21bd01e2de2713.
The witness has positive spectrum \((5,4,4,4,2,2,2,2)\).
Compression gives a five-parameter order-five pencil \(A\), with
\(\|A(z)\|_{\rm op}\le\|z\|\), whose covariance
\(z^TSz=\|A(z)\|_{\rm F}^2\) has the original five leading eigenvalues.
The odd determinant gives \(\lambda_2(S)\le4\).
[The #2722 experiment](flat-product-odd-rectangular-prefix.md)

At any unit reference, use one full SVD alignment of the whole pencil.
Set \(d_i=1-p_i^2\) for the reference singular values and \(\delta=\sum d_i\).
The skew theorem \(\texttt{exists\_nonzero\_rank\_le\_two}\) at Lean merge
2fb1fc2d4fe229fabbb35f319b1498ba83014907 gives a unit transverse witness
with contractive skew part of rank at most two. By #2722 its energy is
at most \(2+\delta+\sum E_{ij}M_{ij}\) with \(M\) doubly stochastic and
\[
2E_{ij}=(c-b)(1-c-b),\quad c=\sqrt{d_id_j},\quad
 b=\sqrt{(1-d_i)(1-d_j)}.
\]
Diagonal corrections vanish. A positive correction needs
\(h=d_i+d_j-1>0\) and satisfies \(2E_{ij}=h(1/(c+b)-1)\le\sqrt h-h\).

## Reduction to three scalars

Write \(a=\lambda_1,\ \eta=p_5-19>0,\ e=4-a=s^2,\ m=\eta+4e\).
The #2722 subclass estimate and \(p_5\le5a\) give \(19/5<a<4\).
At the leading reference \(\delta=1+e<6/5\). Positive edges form a
star because two disjoint edges require \(\delta>2\) and a triangle
requires \(\delta>3/2\). Their directed mass is at most two and
\(\sqrt h-h\le s-e\) for \(0<h\le e<1/5\).
Let \(w\) be the leading reference's skew witness of energy \(f\).
Since the first four eigenvalues sum to at most \(4a\),
\[
3+m\le\ell=\lambda_5\le f\le3+s,\qquad 0<s<1/4,\qquad s-m\le1/16.
\]

There is a unit \(u\) with \(t=\sigma_4(A(u))^2=\sigma_5(A(u))^2\).
Otherwise the leading four-plane singular bundles over \(\mathbb{RP}^4\)
satisfy \(E_R\otimes L\simeq E_L\) via \(A\), with \(L\) tautological.
The strict gap ensures continuity of the spectral projections and
invertibility on each leading four-plane.
For \(h=w_1(L)\), each line complement gives
\(w(E)=1+\alpha(h+h^2+h^3+h^4)\), \(\alpha\in\mathbb F_2\).
The rank-four twist preserves \(w_1\) and gives
\(w_2=(\alpha+3\alpha+6)h^2=0\), forcing both \(\alpha\) to vanish.
The twist then gives \(w_4=h^4\ne0\) on the source in contradiction
with the target.

At \(u\), the energy \(q\ge\ell>3\) gives \(\delta=5-q<2\).
If every correction is nonpositive, \(u\) and its transverse witness
have combined energy at most 7, giving \(p_5\le7+3a<19\).
The two largest deficits are \(d=1-t>1/2\) because a positive edge
exists. The equal internal edge has zero correction. Every positive
edge joins one other index of deficit \(r\) to the repeated pair.
An edge among the other three indices would be disjoint from the
repeated pair, and two distinct other neighbors would also give two
disjoint pairs of total deficit greater than two. The star mass bound
gives combined energy at most \(7+F\), where \(F=2E_{ij}\) on a
positive edge. Counting \(d,d,r\) bounds \(q\) by \(3+2t-r\). Thus
\[
0\le t\le1/2,\quad t<r\le1-t,\quad m\le2t-r,\quad
F=\sqrt{(1-t)r}-\sqrt{t(1-r)}-(r-t)\ge\eta+3e .
\]

Let \(E\) be the leading four-space of \(S\) and \(B_0=7+\eta+3e\).
The gap \(\lambda_4-\ell\ge B_0-2\ell>0\), since \(\ell\le3+s\).
For a unit slice of energy at most \(3+H\), its squared projection
onto \(E\) is at most \((3+H-\ell)/(B_0-2\ell)\).
For \(H\le1/2\) the quotient decreases in \(\ell\), since the derivative
has numerator \(2(3+H)-B_0<0\). At \(\ell=3+m\) it is \((H-m)/g\)
with \(g=1-\eta-5e\). Also \(0<g\le1\) and \(g-(H-m)=1-e-H>0\).

Choose a maximizing correction \(F_0=2E_{ij}>0\) at the leading
reference, with deficits \(r_0\le d_0\) and corresponding \(h_0,c_0,b_0\).
Then \(f\le3+e+F_0\) implies \(F_0\ge\eta+3e\), and
\[
c_0+b_0=\frac{h_0}{h_0+F_0}\le e/m\le1/4,\qquad
r_0\le2(c_0+b_0)^2\le1/8,\qquad b_0\le1/8.
\]
Delete the leading alignment's row and column of deficit \(d_0\).
The retained skew part and the removed border each have rank at most
two. On the retained hyperplane, contraction gives
\((x^TPx)^2+(x^TH_{\rm sym}x)^2\le1\) for unit \(x\), so the retained
symmetric part has squared operator norm at most \(1+e-d_0\), the
sum of the retained deficits.
A kernel vector of the rank-at-most-four remainder gives
\(\sigma_5(A(w))\le J=\sqrt{e+8b_0^2/7}\), using
\(1-d_0=b_0^2/(1-r_0)\).
Since \(F_0=\sqrt{h_0+b_0^2}-b_0-h_0\) is increasing in
\(h_0\in[0,e]\), we have \(f\le3+z\) for \(z=\sqrt{e+b_0^2}-b_0\).

For \(\eta\ge1/64\), \(m\ge s/2\) by completing the square, and
\(m\le z\) gives \(b_0\le3s/4\). Hence \(J^2\le(23/14)s^2<1/9\),
\(J-s\le3b_0/7\), and \(s-z\ge5b_0/8\).
Put \(V=(z-m)/g\) and \(V_0=(s-m)/g\).
Since \(s-m\le1/16\) and \(g\le1\), rationalizing gives
\(\sqrt{V_0}-\sqrt V\ge5b_0/4\), also true when \(V_0=0\) and \(b_0=0\).
The arcsine derivative is at least one and at most \(9/8\) on
\([0,1/3]\). It follows that
\(\arcsin J+\arcsin\sqrt V\le\arcsin s+\arcsin\sqrt{V_0}\).

The projective angle \(\theta\) between \(u,w\) is at most the sum of
their angles to \(E^\perp\). The squared projection of \(u\) is at most
\(U=(2t-r-m)/g\). For a least right singular vector \(y\) of \(A(w)\),
each functional \(z'\mapsto x^TA(z')y\) for unit \(x\) has norm at
most one and absolute value at \(w\) at most \(J\).
Maximizing \(\alpha\cos\theta+\sqrt{1-\alpha^2}\sin\theta\) over
\(0\le\alpha\le J\), then taking the supremum over \(x\) and testing
\(y\) for the least singular value at \(u\), gives
\[
\arcsin\sqrt t\le
\min(\pi/2,\arcsin s+\arcsin\sqrt{V_0}+\arcsin\sqrt U).
\]

## Exact closed-box check

Set \(\eta_*=1029/50000>1/64\). Cover
\([0,1/4]\times[0,1/2]\times[0,1]\) by closed dyadic bisection.
The projection quotient decreases in \(\eta,e\) for \(H\le1/2\)
since the derivative numerators are \(H-1+e\) and \(5H-4-\eta\).
With \(g_*=1-\eta_*-5s_{\rm lo}^2>0\), the projection upper bounds are
\[
V_*=\frac{\max_{[s_{\rm lo},s_{\rm hi}]}(s-4s^2)-\eta_*}{g_*},\qquad
U_*=\frac{\min(t_{\rm hi},2t_{\rm hi}-r_{\rm lo})-\eta_*-4s_{\rm lo}^2}{g_*}.
\]
The maximum uses \(1/8\) clamped to the interval. Negative numerators
exclude a box. The other linear tests use \(r>t\) and \(r+t\le1\).

For energy, bound the three terms of \(F\) separately. When
\(4r_{\rm hi}\le1-t_{\rm hi}\) and \(4t_{\rm hi}\le1-r_{\rm hi}\),
the corresponding terms in the partial derivatives yield
\(\partial_rF\ge0,\ \partial_tF\le0\), so use \(F(t_{\rm lo},r_{\rm hi})\)
by continuity. The comparison is \(\sqrt C<\sqrt D+k\) with \(k>0\).
For \(R=C-D-k^2\), test \(R<0\) or \(R^2<4Dk^2\).

For the angle put \(T=t_{\rm lo},\ P=s_{\rm hi}^2,\ U=U_*,\ V=V_*\).
With \(T>P\) and \(U+V<1\), compare the squared sines of the acute
difference and sum using
\[
D=T+P-2TP-(U+V-2UV),\quad I=TP(1-T)(1-P),\quad K=UV(1-U)(1-V).
\]
The strict exclusion is \(D>0\), \(R=D^2-4(I+K)>0\), and
\(R^2>64IK\). These are the guarded squarings of
\(D>2(\sqrt I+\sqrt K)\). The replay clears denominators with
integers on a \(2^{24}\) grid and uses the exact rational threshold.
Both children contain the midpoint and every leaf must pass an
exclusion test.

~~~sh
python3 -I -B experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py
~~~

The replay gives 917 linear, 175636 energy, and 210755 angular
exclusions after 387307 splits. Reaching the split limit or the grid
resolution raises an error. This checks the scalar exclusion, which,
with the matrix reduction and attainment, yields the strict bound.
Full-class sharpness at 19 remains open.
