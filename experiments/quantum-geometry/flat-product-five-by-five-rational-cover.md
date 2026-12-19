# A rational interval certificate for the five-by-five leading sum

Let \(C\) be real symmetric PSD on \(\mathbb R^5\otimes\mathbb R^5\) with
\((x\otimes y)^TC(x\otimes y)\le\|x\|^2\|y\|^2\) for all real \(x,y\).
The sum \(p_5(C)\) of its five largest eigenvalues with multiplicity has
attained maximum \(19\le M<4751/250=19.004\) over arbitrary original
Gram rank. The feasible set is closed
and bounded because \(0\le C_{ii}\le1\) and \(|C_{ij}|^2\le C_{ii}C_{jj}\).
The leading sum is continuous and therefore attains its maximum.
A positive cap \(B\) scales both bounds by \(B\), and a zero cap forces \(C=0\).
At unit cap the subclass \(\lambda_1(C)\ge4\) has maximum 19.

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

The paired Gram certificate at \(190133/10000\) is the #2825
baseline at merge 022770ab816d69dca4b9a8322242728ee915a164.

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
The bound on \(b_0\) uses \(b_0<c_0\) on the positive edge.
Delete the leading alignment's row and column of deficit \(d_0\).
The whole skew part and the removed symmetric border each have rank
at most two. On the retained hyperplane, contraction gives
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

## Two-sided plane constraint

Continue with the actual slices \(U=A(u)\) and \(W=A(w)=H_{\rm sym}+K\)
in the single leading SVD alignment. Orient \(u\) and \(U\) together so
that \(c=u\cdot w\ge0\). Contraction for every real \(\alpha,\beta\) gives
\(\|\alpha U+\beta W\|_{\rm op}^2\le\alpha^2+2c\alpha\beta+\beta^2\),
and the transpose obeys the same bound. Testing on unit right and left
vectors \(v,k\) gives two nonnegative quadratic forms in \(\alpha,\beta\).
Their coefficient minors give
\[
\begin{aligned}
(c-\langle Uv,Wv\rangle)^2&\le(1-\|Uv\|^2)(1-\|Wv\|^2),\\
(c-\langle U^Tk,W^Tk\rangle)^2&\le(1-\|U^Tk\|^2)(1-\|W^Tk\|^2).
\end{aligned}
\]
These inequalities include zero diagonal coefficients. For paired
least singular vectors \(Wv=jk,\ W^Tk=jv\), with \(j=\sigma_5(W)\),
both mixed terms are \(jd\), with \(d=k^TUv\) signed. Thus
\[
(c-jd)^2\le(1-j^2)\bigl(1-\max(\|Uv\|^2,\|U^Tk\|^2)\bigr).
\]
When \(j=0\), any unit pair from the right and left kernels works.
When \(j=1\), the inequality forces \(d=c\).
For the two norms \(x,y\) in either minor, Cauchy--Schwarz gives
\(c\le xy+\sqrt{(1-x^2)(1-y^2)}\), so
\(|\arcsin x-\arcsin y|\le\theta=\arccos c\).
The projective angle is at most the sum of the angles of \(u,w\) to
the common bottom eigenline. The squared projection bounds onto
the leading four-space are \(X=(2t-r-m)/g\) for \(u\) and
\(V_f=(f-3-m)/g\le V\le V_0\) for \(w\).

The collision guarantees dimension at least two for
\(\ker(U^TU-tI)\). On any two-dimensional subspace of this kernel,
\(\|Uy\|=\sqrt t\) for unit \(y\). The singular-value min-max principle
thus gives
\[
\sigma_4(W)\le
\sin\min(\pi/2,\arcsin\sqrt t+\arcsin\sqrt X+\arcsin\sqrt{V_0}).
\tag{1}
\]
Using the same scalar minor on a least right singular vector of \(W\)
gives
\[
\arcsin\sqrt t\le\arcsin J+\arcsin\sqrt X+\arcsin\sqrt{V_f}.
\tag{2}
\]

Define the angular slack \(A_0\) and the energy deficit \(\Delta\) by
\[
A_0=\arcsin s+\arcsin\sqrt X+\arcsin\sqrt{V_0}-\arcsin\sqrt t,
\qquad \Delta=3+s-f.
\]
By (2) and the previous bounds
\(\arcsin\sqrt{V_0}-\arcsin\sqrt V\ge5b_0/4\) and
\(\arcsin J-\arcsin s\le27b_0/56\), we have
\(A_0\ge43b_0/56\ge0\). In particular the scalar angular bound
\(\arcsin\sqrt t\le\min(\pi/2,\arcsin s+\arcsin\sqrt X+\arcsin\sqrt{V_0})\) holds.
If \(s>m\), rationalize the square-root difference and use the
arcsine derivative lower bound one to obtain
\[
\frac{\Delta}{2\sqrt{g(s-m)}}\le
\arcsin\sqrt{V_0}-\arcsin\sqrt{V_f}
\le A_0+\arcsin J-\arcsin s.
\]
Since \(J^2-s^2=8b_0^2/7\), the derivative upper bound \(9/8\) gives
\[
\Delta\le2\sqrt{g(s-m)}
\left(A_0+\frac98\frac{4b_0^2}{7s}\right).
\tag{3}
\]
When \(s=m\), the energy bounds give \(\Delta=0\) directly.

Order the leading alignment so the deficit \(d_0\) is last. The
total deficit off this index is \(1+e-d_0<1\), so all positive
corrections meet this index. Their directed mass in the same doubly
stochastic matrix \(M\) is at most \(2(1-M_{55})\).
Consequently \(\|H_{\rm sym}\|_F^2\le1+s-(s-e)M_{55}\) and
\(f\le3+s-(s-e)M_{55}\), since \(\|K\|_F^2\le2\).
In the #2722 completion with contraction factor \(L\),
\((H_{\rm sym})_{55}^2=d_0 L_{55}^2\le M_{55}\).
Write
\[
H_{\rm sym}=\begin{pmatrix}H_4&h\\h^T&d\end{pmatrix},
\qquad d^2\le\Delta/(s-e),\qquad \|H_4\|_{\rm op}\le J.
\]
The retained-corner bound is the same one used to bound the least
singular value. If \(\varepsilon\ge J\), then \(\|H_4\|_F^2\le4\varepsilon^2\)
and the energy of the border satisfies
\[
2\|h\|^2\ge1+s-\Delta-4\varepsilon^2-d^2.
\]
The symmetric border with zero retained corner has two singular
values at least \(\|h\|-|d|/2\), by the two eigenvalues
\((d\pm\sqrt{d^2+4\|h\|^2})/2\). Singular-value perturbation then bounds
\(\sigma_2(H_{\rm sym})\ge\|h\|-|d|/2-\varepsilon\).

The skew part has rank at most two and its two possible nonzero
singular values coincide at \(\kappa\). The energy bounds give
\(\kappa^2\ge1-\Delta/2\). In the guards below this is positive.
For the orthogonal projector \(R\) onto the rank-two skew support,
contraction yields
\[
H_{\rm sym}^2-K^2=(W^TW+WW^T)/2\preceq I,\qquad
\|H_{\rm sym}R\|_F^2\le2(1-\kappa^2)\le\Delta.
\]
Set \(H_0=(I-R)H_{\rm sym}(I-R)\).
Orthogonal block expansion gives
\(\|H_{\rm sym}-H_0\|_F^2\le2\|H_{\rm sym}R\|_F^2\le2\Delta\).
For \(\rho\ge\sqrt{2\Delta}\), singular-value perturbation gives
\(\sigma_2(H_0)\ge\|h\|-|d|/2-\varepsilon-\rho\).
The two skew singular values and the two lower-bounded singular
values of \(H_0\) act on orthogonal spaces. Perturbing their sum once
more by \(H_{\rm sym}-H_0\) yields
\[
\sigma_4(W)\ge
\min(\kappa,\|h\|-|d|/2-\varepsilon-\rho)-\rho.
\tag{4}
\]

For \(1/25\le s\le1/20\) and \(\sqrt{V_0}\le3/20\),
\(\sqrt{g(s-m)}=g\sqrt{V_0}\le3/20\).
Using (3), the symmetric border bound and (4), the following exact
rational constants give strict bounds in each of two guards.
In both rows use \(\varepsilon=51/1000\), \(\|h\|>71/100\) and
\(\kappa>71/100\).

| Upper bound on \(A_0\) | Upper bound on \(b_0\) | Upper bound on \(\Delta\) | Upper bound on \(\lvert d\rvert\) | \(\rho\) | Strict lower bound on \(\sigma_4(W)\) | Exclusion cap from (1) |
|---|---|---|---|---|---|---|
| \(1/750\) | \(1/500\) | \(1/2200\) | \(11/100\) | \(31/1000\) | \(271/500\) | \(27/50\) |
| \(1/3000\) | \(1/2000\) | \(1/9000\) | \(55/1000\) | \(15/1000\) | \(1203/2000\) | \(3/5\) |

The replay checks each constant comparison using rational arithmetic.
All the estimates concern the same \(W\) selected by the leading
skew theorem and the actual collision \(U\).

## Completion concentration

Label the deleted index \(0\) and a maximizing positive edge \((i,0)\).
Put \(Q=e-h_0\), the sum of the deficits at the other three indices,
and \(a_0=1-(M_{i0}+M_{0i})/2\). Use the same contraction \(L\)
and doubly stochastic \(M\ge (L_{ij}^2)\) from the weighted completion.
The energy bound gives \(F_0\ge s-e-\Delta\), and \(F_0\le\sqrt{h_0}-h_0\).
Thus
\[
\Delta\ge(s-\sqrt{h_0})(1-s-\sqrt{h_0})
       \ge Q(1-2s)/(2s).
\]
Every other positive edge meets \(0\) and has \(h\le Q\), so its
correction is at most \(\sqrt Q\). Their combined directed mass is
at most \(2a_0\). Applying the energy bound with \(F_0\le s-e\) gives
\[
(s-e-\sqrt Q)a_0\le\Delta,\qquad 0\le a_0\le1.
\]

Write \(a_{jk}=\sqrt{(1-p_j)(1+p_k)}\) in the completion formula
\((H_{\rm sym})_{jk}=(a_{jk}L_{jk}+a_{kj}L_{kj})/2\).
Weighted Cauchy--Schwarz on a principal corner bounds its Frobenius
square by the sum of \(w_{jk}M_{jk}\) over that corner, with
\[
w_{jk}=(a_{jk}+a_{kj})a_{jk}/2
      =\operatorname{row}_j+\operatorname{col}_k+F_{jk}/2,\quad
\operatorname{row}_j=(d_j+1-p_j)/2,\quad
\operatorname{col}_j=(d_j+p_j-1)/2.
\]
The two weights at each index are nonnegative and sum to \(d_j\).
Inside the retained corner all corrections \(F_{jk}\le0\). The
three indices other than \(i,0\) contribute at most \(Q\) using the
row and column sums of one. At \(i\) the retained sums are at most
\(1-M_{i0}\) and \(1-M_{0i}\). Since \(d_i\le R=e+8b_0^2/7\),
this gives \(\|H_4\|_{\rm F}^2\le Q+2Ra_0\). If \(R\le15/64\),
then \(p_i\ge7/8\) and \(1-p_i\le8d_i/15\), so each weight at \(i\)
is at most \(23d_i/30\). This sharpens the bound to \(Q+(23/15)Ra_0\).

Pad \(H_4\) by zero in the deleted row and column to form \(E_4\).
The remainder \(W-E_4\) has rank at most four, since it is the sum
of the rank-at-most-two skew part and the rank-at-most-two symmetric
border. On a unit right kernel vector of \(W-E_4\),
\(\|Wv\|=\|E_4 v\|\le\|H_4\|_{\rm F}\). On a unit left kernel vector the
same bound holds for \(\|W^Tk\|\). Each corresponding norm of \(U\) or
\(U^T\) is at least \(\sqrt t\). Either side of the plane constraint
therefore gives
\[
\sqrt t\le \sin\min\bigl(\pi/2,\arcsin\min(1,\|H_4\|_{\rm F})
                      +\arcsin\sqrt X+\arcsin\sqrt{V_0}\bigr).
\tag{5}
\]
To bound the corner, use \(b_0\le\min(3s/4,56A_0/43)\) and
\(\Delta\le s-m\) with (3). When \(\Delta<s\),
\(f\le3+\sqrt{s^2+b_0^2}-b_0\) implies
\(b_0\le\Delta+\Delta^2/(2(s-\Delta))\).

## Third-slice constraints

Use the leading slice \(P=A(z_0)\) in the same frame as \(W\) and
\(U\). The collision's auxiliary SVD is used only for the scalar
energy and deficit estimates. The estimates below use \(\eta>0\). The older angular guard
\(\eta\ge1/64\) is used only in the earlier covers. The bound
\(f\le3+\sqrt{e+b_0^2}-b_0\) gives
\[
b_0\le\min\!\left(\tfrac18,\frac{e-m^2}{2m},
                 \Delta+\frac{\Delta^2}{2(s-\Delta)}\right),
\qquad 0\le\Delta\le s-m<s .
\]
Write \(R=e+8b_0^2/7\) for the retained deficit bound. The completion
weights above also give \(\|E_4\|_{\rm F}^2\le R\) directly by summing
the retained row and column weights. A unit \(v\) can be chosen
orthogonal to the deleted coordinate, the off-diagonal symmetric
border, and the at most two-dimensional range of \(K\). In particular
\[
Wv=W^T v=E_4v=B,\qquad
j^2=\|B\|^2\le\min(R,Q+2Ra_0).
\]
Use \(Q+(23/15)Ra_0\) in place of \(Q+2Ra_0\) when \(R\le15/64\).
Here \(j\) denotes this common norm. The unsigned plane bound gives
both \(\|Uv\|,\|U^Tv\|\le L=\sin\min(\pi/2,\arcsin j+\theta)\).
Each norm is at least \(\sqrt t\).

Let \(V_*=(s-m-\Delta)/g\), and put \(\beta=\langle z_0,u\rangle\).
The leading four-space contains \(z_0\) and \(w\perp z_0\), so
the inner product in the remaining three directions has magnitude
at most \(\sqrt{V_*}\sqrt{X-\beta^2}\). The reverse triangle
inequality with the bottom-line contribution gives
\[
c\ge A-\sqrt{V_*}\sqrt{X-\beta^2},\qquad
A=\sqrt{(1-X)(1-V_*)},\quad |\beta|\le\sqrt X .
\]
Through the same bottom line, \(\theta\le\min(\pi/2,\arcsin\sqrt X+
\arcsin\sqrt{V_*})\).

For a retained unit \(x\), the functional \(z\mapsto x^TA(z)x\) has
norm at most one and value at least \(\sqrt{1-R}\) on \(z_0\).
Thus the retained symmetric corner of \(A(z)\) has operator norm at
most \(\sqrt R\|z\|\) for \(z\perp z_0\). Average the left and right
squared norm quadratic forms at \(v\) before taking their minor.
With \(D_v=(\|Uv\|^2+\|U^Tv\|^2)/2\ge t\), this gives
\[
c\le \langle B,\operatorname{sym}(U)v\rangle+
       \sqrt{(1-j^2)(1-D_v)}.
\]
The mixed term is at most \(j(|\beta|+\sqrt R)\). The transverse
functional \(z\mapsto\langle B,\operatorname{sym}(A(z))v\rangle\)
also has value \(j^2\) at \(w\) and norm at most \(j\sqrt R\).
Resolving \(u\) along \(z_0,w\) and their orthogonal complement
therefore bounds the mixed term by \(j|\beta|+cj^2+B_*\), where
\(B_*=j\sqrt{R-j^2}\sin\theta\le\min(R/2,j\sqrt R)\sin\theta\).
Combining each estimate with the covariance lower bound absorbs
\(\sqrt{V_*}\sqrt{X-\beta^2}+j|\beta|\) into \(G=\sqrt{X(V_*+j^2)}\)
by Cauchy--Schwarz. For the first estimate, apply Cauchy--Schwarz
again to \(j\sqrt R+\sqrt{(1-j^2)(1-t)}\). For the second, use
\(c\le1\) and \(\sqrt{1-j^2}\le1-j^2/2\).
The two signed tests thus require
\[
A\le G+\sqrt{1-t+R},\qquad
A\le G+\sqrt{1-t}+(1-\sqrt{1-t}/2)j^2+B_* .
\]
Keeping \(D_v\) in the averaged minor gives \(D_v\le1-C_0^2\)
if \(C_0=A-G-j^2-B_*>0\).

### Fourth singular value of the same witness

The deleted diagonal square is at most \(D_0=\min(1,\Delta/(s-e))\).
The two opposite-sign eigenvalues of the symmetric border, the
energy lower bound \(\|H_{\rm sym}\|_{\rm F}^2\ge1+s-\Delta\), and
Weyl's inequality give opposite-sign eigenvalues of \(H_{\rm sym}\)
of magnitude at least
\[
\mu=\sqrt{(1+s-\Delta-R)/2-D_0/4}-\sqrt{D_0}/2-\sqrt R
\]
when the radical is defined and \(\mu>0\).
Let \(\Pi\) project onto the skew support of \(K\), which has dimension
two since \(\|K\|_{\rm F}^2\ge2-\Delta>0\). As above,
\(\|H_{\rm sym}\Pi\|_{\rm F}^2\le\Delta\) and
\(\kappa\ge\sqrt{1-\Delta/2}\). For an eigenvector \(x\) of \(H_{\rm sym}\)
with \(|\lambda|\ge\mu\), put \(d^2=\|\Pi x\|^2\le\Delta/\mu^2\).
The Rayleigh numerator on \((I-\Pi)x\) is
\(\lambda(1-2d^2)+\langle\Pi x,H_{\rm sym}\Pi x\rangle\).
The last term has absolute value at most \(\sqrt\Delta\,d^2\).
If \(\mu^2>2\Delta\), division by \(1-d^2\) gives opposite-sign
Rayleigh bounds on the compressed \(H_{\rm sym}\) of magnitude at least
\(h_*=\mu-(\mu+\sqrt\Delta)\Delta/(\mu^2-\Delta)\).

On the four-space formed by the skew support and the two corresponding
compressed eigenvectors, the diagonal blocks of \(W\) have least
singular values at least \(k_*=\sqrt{1-\Delta/2}-\sqrt\Delta\) and
\(h_*\) when positive. The off-diagonal blocks have norm at most
\(\sqrt\Delta\). For unit input with block norms \(x,y\), Cauchy--Schwarz
and the two reverse triangle inequalities bound the projected output
norm below by \(k_*x^2+h_*y^2-2\sqrt\Delta\,xy\).
Its least quadratic eigenvalue
\[
q_*=\tfrac12\left(k_*+h_*-\sqrt{(k_*-h_*)^2+4\Delta}\right)
\]
is a lower bound for \(\sigma_4(W)\) whenever it is positive.
The unsigned minor on the two-dimensional least right space of \(U\)
gives the cap \(\sin\min(\pi/2,\arcsin\sqrt t+\theta)\).

### Transport through the collision slice

Transpose the whole pencil if needed to select the smaller norm
\(b_U=\|Uv\|\). Let \(b_{\max}^2\) be the upper bound on \(b_U^2\)
from \(D_v\), or one if \(C_0\le0\). A contradiction follows if
\(b_{\max}^2<t\). Since \(\|U\|_{\rm F}^2\ge3+m\) and the first two
squared singular values are at most one, the gap above the bottom
pair is at least \(\gamma=1+m-3t\). When \(\gamma>0\) and
\(\delta_U=\sqrt{(b_{\max}^2-t)/\gamma}<1\), the normalized projection
onto the right least space has the form \(v_R=pv+z\) with
\(0\le p\le1\) and \(\|z\|\le\delta_U\). Set \(y=Uv_R/\sqrt t\).
Then \(y\) is unit and \(U^Ty=\sqrt t\,v_R\). The third-slice
quadratic-form bound above gives \(|v^TUv|\le\sqrt X+\sqrt R\).
Consequently
\[
|\langle v,y\rangle|\le(\sqrt X+\sqrt R+L\delta_U)/\sqrt t,\qquad
\langle U^Ty,W^Ty\rangle\le\sqrt t\,j+\sqrt t\,\delta_U\|W^Ty\|.
\]
For the alternative \(y=Uv/b_U\), the alignment bound is
\((\sqrt X+\sqrt R)/\sqrt t\). The mixed bound is
\(b_Uj+\mathrm{err}\,\|W^Ty\|\) with
\(\mathrm{err}^2\le(1-t)(b_{\max}^2-t)/t\). Indeed the spectral
inequality \(a^2\le(1+t)a-t\) on \(a\in[t,1]\), applied to \(U^TU\),
bounds \(\|U^Ty-b_Uv\|^2\) by
\((1-b_U^2)(b_U^2-t)/b_U^2\). Both constructions use \(t>0\).

For either construction, if \(\alpha<1\) bounds \(|\langle v,y\rangle|\),
min-max on \(\operatorname{span}(v,y_\perp)\), where \(y_\perp\) is the
unit component perpendicular to \(v\), gives
\[
\|W^Ty\|\ge\sqrt{\max(0,q_*^2-j^2)}\sqrt{1-\alpha^2}-\alpha j
\]
when \(q_*>0\). With a positive lower bound \(x_0\) for this norm,
the left minor bounds \(c\) by
\(\mathrm{mix}+\mathrm{err}\,x+r_t\sqrt{1-x^2}\) at \(x=\|W^Ty\|\),
using the corresponding mixed bound and \(r_t\ge\sqrt{1-t}\).
At outward upper bounds on \(\mathrm{err},r_t\), this expression is
nonincreasing on \([x_0,1]\) if
\(x_0^2(\mathrm{err}^2+r_t^2)\ge\mathrm{err}^2\).
Evaluate at \(x_0\) and compare strictly with the covariance lower
bound on \(c\).

### Refinements for the 19.0158 cover

Let \(S\) be the two-dimensional skew support and \(\Pi\) its orthogonal
projection. Averaging the squared norms of \(W\) and \(W^T\) on an
orthonormal basis of \(S\) gives
\(\|H_{\rm sym}\Pi\|_{\rm F}^2+2\kappa^2\le2\).
Write \(H_S\) for the compression of \(H_{\rm sym}\) to \(S\). In order
two the compressed \(W\) has determinant
\[
\kappa^2+\det H_S\ge\kappa^2-\tfrac12\|H_S\|_{\rm F}^2
                 \ge2\kappa^2-1\ge1-\Delta>0.
\]
Its largest singular value is at most one, so its least singular value
is at least \(1-\Delta\). Use this lower bound for \(k_*\).

Let \(J\) be an upper bound on \(\|E_4\|_{\rm F}\) from the corner
estimates, which also bounds \(j\). Let \(h\) be the off-diagonal
symmetric border vector. Then
\[
2\|h\|^2\ge 1+s-\Delta-D_0-J^2.
\]
When this lower bound is positive, compress \(H_{\rm sym}\) to the
deleted coordinate and \(h/\|h\|\). Its diagonal entries have magnitudes
at most \(a=\sqrt{D_0}\) and \(b=J\). Comparing in Loewner order
with diagonals \((a,b)\) and \((-a,-b)\) at the same off-diagonal
entry \(\|h\|\), and using interlacing, gives a second lower bound on
both signed eigenvalue magnitudes,
\[
\mu_{\rm border}
=\sqrt{(1+s-\Delta-D_0-J^2)/2+(a-b)^2/4}-(a+b)/2
\]
when positive. The bound increases with the squared border norm and
decreases with each diagonal magnitude. Round the squared border
bound down and the magnitudes up before forming \((a-b)^2\), then round
the square root and half difference down. Take the larger of this
bound and the earlier Weyl bound for \(\mu\), with the same Rayleigh
quotient guard \(\mu^2>2\Delta\).

The transverse part of \(z\mapsto v^TA(z)v\) has norm at most \(\sqrt R\),
and its value at \(w\) is \(v^TB\), of magnitude at most \(j\).
Resolving \(u\) along \(z_0,w\) and the orthogonal component of norm at most
\(\sin\theta\) gives the refined diagonal bound
\[
|v^TUv|\le\sqrt X+\min(\sqrt R,J+\sqrt R\sin\theta).
\]
Use this rounded-up numerator bound in both transport tests.

### Paired Gram constraints for the 19.0142 cover

Orient the collision coefficient \(u\) so that \(c=\langle w,u\rangle\ge0\).
With \(b=|\beta|\), the coefficient Gram of \(z_0,w,u\) has determinant
\(q^2=1-b^2-c^2\). The norm of the component of \(u\) orthogonal to
\(z_0,w\) is \(q\). On a closed interval \([b_{\rm lo},b_{\rm hi}]\),
bound \(c\) below by \(c_{\rm lo}=\max(0,A-\sqrt{V_*(X-b_{\rm lo}^2)})\)
using the outward upper bounds on \(X,V_*\). Then bound \(q^2\) above by
\(1-b_{\rm lo}^2-c_{\rm lo}^2\). A strictly negative upper bound excludes
the interval, and zero permits a vanishing orthogonal component.

Contraction gives positive semidefiniteness of the coefficient Gram
minus the physical Gram of \((Pv,B,Uv)\) and also of \((Pv,B,U^Tv)\).
The \(w,u\) minor of their average gives
\[
(c-M_v)^2\le(1-j^2)(1-D_v),\qquad
M_v=\langle B,\operatorname{sym}(U)v\rangle .
\]
The transverse functional has value \(j^2\) at \(w\), so its restriction
perpendicular to \(w\) has norm at most \(j\sqrt{R-j^2}\), including at
\(j=0\). With outward upper bounds \(q_{\rm hi}\) and \(J\), this yields
\[
M_v\le cj^2+T,\qquad T=b_{\rm hi}J+q_{\rm hi}\min(R/2,J\sqrt R),
\qquad
|v^TUv|\le b_{\rm hi}+\min(\sqrt R,J+q_{\rm hi}\sqrt R).
\]
The retained deficit satisfies \(R\le1/16+1/56\) before rounding.
Even with outward rounding \(J<1\). Dividing the minor by \(1-j^2\)
and using the positive part gives
\[
D_v\le d_{\rm hi}=1-\max(0,c_{\rm lo}k-T/k)^2,\qquad
k=\sqrt{1-J^2}.
\]
Indeed \(c_{\rm lo}x-T/x\) increases for \(x>0\), and
\(\sqrt{1-j^2}\ge k\). The replay rounds \(k\) and \(c_{\rm lo}k\)
down, \(T\) and its quotient by the rounded-down \(k\) up, and the
squared positive part down before subtracting it from one.
If \(d_{\rm hi}<t\) the interval is excluded. Otherwise the smaller
squared norm of \(Uv,U^Tv\) is at most \(d_{\rm hi}\) and both norms
are at most \(\min(1,\sqrt{2d_{\rm hi}-t})\). In the two transport
tests use this bound for \(L\), \(d_{\rm hi}\) for \(b_{\max}^2\),
and the displayed diagonal bound and \(c_{\rm lo}\) from the same
interval. The guards and strict comparisons in the transport tests
continue to apply.

### Shared left and right projections for the projected transport

In a paired Gram interval retain \(D_v\le d_{\rm hi}\). Let \(E_R,E_L\)
be the right and left spaces of the bottom singular pair of \(U\),
with orthogonal projectors \(P_R,P_L\). With \(t>0\) and
\(\gamma=1+m-3t>0\), the squared singular values off these spaces
are at least \(t+\gamma\). Set \(x_R=\|(I-P_R)v\|\) and
\(x_L=\|(I-P_L)v\|\). The gaps for \(U^TU,UU^T\) give
\[
 x_R^2+x_L^2\le 2(D_v-t)/\gamma,\qquad
 x_R x_L\le (D_v-t)/\gamma.
\]
After the same whole-pencil transpose used in the projected transport,
the selected norm is the smaller one, so
\(x_R^2\le (D_v-t)/\gamma\).
Put \(h=(d_{\rm hi}-t)/\gamma\). When \(h<1\), we can use
\(v_R=P_R v/\|P_R v\|\) and \(y=Uv_R/\sqrt t\). Orthogonality of the
left singular spaces gives the identity
\[
 v^TUv=\|P_Rv\|\sqrt t\,\langle v,y\rangle+
             \langle(I-P_L)v,U(I-P_R)v\rangle .
\]
The last term has absolute value at most \(x_R x_L\) by contraction.
Consequently an upper bound \(D_{\rm diag}\) on \(|v^TUv|\) gives
\[
 |\langle v,y\rangle|
 \le \frac{D_{\rm diag}+h}{\sqrt{1-h}\sqrt t}.
\]
Use the minimum of this bound and the earlier projected alignment
bound. The projected mixed and stationarity tests then apply unchanged.
For a closed box use \(h\le(d_{\rm hi}-t_{\rm lo})/
(1+m_{\rm lo}-3t_{\rm hi})\) when the denominator is positive. Round
this numerator contribution upward. Round both denominator factors
down, with \(\sqrt{1-h}\) bounded via the upward-rounded
\(\sqrt h\). A vanishing rounded denominator skips this refinement.

## Exact closed-box check

The Schur estimate can retain the dependence between the diagonal and
off-diagonal blocks of the symmetric part \(H\). On the skew support,
write \(A\) for its diagonal block and \(C\) for the cross block. Set
\(a=\|A\|_{\rm op}\). The support energy bound gives
\(\|C\|_{\rm op}^2\le\Delta-a^2\). If \(H\) has a positive eigenvalue
at least \(\mu\), with \(\mu^2>2\Delta\), eliminating its component
in the skew support gives a Rayleigh quotient on the complement at
least \(\mu-(\Delta-a^2)/(\mu-a)\). Set
\(x=\mu-\sqrt{\mu^2-\Delta}\). The identity
\(\Delta=2\mu x-x^2\) yields
\((\Delta-a^2)/(\mu-a)\le2x\) from \((a-x)^2\ge0\).
Apply the same argument to \(-H\). The resulting lower bound on
both signed magnitudes is \(2\sqrt{\mu^2-\Delta}-\mu\).

In the common evaluation estimate, the transverse remainder is
also at most
\[
 b j+qj\sqrt{R-j^2}\le\sqrt{R(b^2+q^2R)}.
\]
Replace \(j\) before the second radical by \(\sqrt R\) and use
Cauchy–Schwarz for the pairs \((j,\sqrt{R-j^2})\) and
\((b,q\sqrt R)\). Use the smaller of this estimate and the previous
remainder bound. The replay rounds both improvements outward.

Use \(\eta_*=665/50000\) for the endpoint and retain the paired Gram
cover at \(680/50000\). Use \(\eta_*=790/50000\) for the refined
third-slice cover and \(\eta_*=795/50000\) for the earlier cover, on the same
grid \(N=50000\cdot2^{24}\). The linear and energy exclusions use the
earlier outer cuts described below. In a surviving outer box, the
projection quotient \((H-\eta-4e)/(1-\eta-5e)\) decreases in
\(\eta,e\) for \(H\le1/2\). Its derivative numerators are \(H-1+e\)
and \(5H-4-\eta\). For \(V_*\) use \(H=s_{\rm hi}-\Delta_{\rm lo}\).
The closed inner interval \([0,s_{\rm hi}-m_{\rm lo}]\) contains
every feasible \(\Delta\). The six leaf labels are unsigned residual,
first and second signed minors,
fourth singular value, unprojected transport or \(b_{\max}^2<t\),
and projected transport. The projected test is attempted before
unprojected transport. The replay tries rule 6 on a remaining
\(\Delta\) interval when \(t_{\rm lo}>0\) and the interval width is at
most \(1/512\). The rule requires closed bisection to exclude the entire
\(b\) interval from zero to the outward upper bound on \(\sqrt X\).
The \(b\) cover uses depth four. An unresolved \(b\) child leaves its
\(\Delta\) interval for further subdivision.

Round all bounds outward with integer square roots and divisions.
Use a positive lower denominator for each refinement, cap sine
addition at \(\pi/2\), and skip the fourth-value or transport test
when its stated guards fail. Lower endpoints for \(k_*,h_*\) and an
upper endpoint for \(\sqrt\Delta\) lower the quadratic on nonnegative
block norms. The transport test checks the stationary condition on
the very same upper pair used to evaluate its right-hand side.
The root box and each inner interval are split into closed children
sharing the midpoint. Inner depth six or grid exhaustion with an
unexcluded child causes outer refinement. An unexcluded outer box
at grid resolution or the split limit causes a nonzero exit.

Outer count slots 0 and 1 correspond to the linear and energy cuts.
An outer box excluded by a complete inner cover goes in slot
\(2+\operatorname{OR}(1\ll i)\), over all its accepting inner rules \(i\).
The 19.0159 regression uses 72,758 outer splits and excludes all 72,759
leaves with the earlier estimates. The refined replay uses 78,532
outer splits and excludes all 78,533 leaves. It excludes the closed
threshold \(\eta\ge790/50000\), so attainment gives the strict upper
bound \(M<95079/5000\), an improvement of \(1/10000\).
The paired Gram replay uses 35,516 outer splits and excludes all
35,517 leaves, of which 11,448 use rule 6. It excludes the closed
threshold \(\eta\ge680/50000\). Since \(19+680/50000=95068/5000\),
attainment gives \(M<95068/5000\), an improvement of \(1/5000\)
over the 19.0138 endpoint.

The same paired Gram rules at \(\eta_*=665/50000\) use 57,021 outer
splits and exclude all 57,022 leaves, of which 23,992 use rule 6.
The closed threshold includes \(\eta=665/50000\), so every feasible
\(C\) has \(p_5(C)<19+665/50000=190133/10000\). Applying this strict
inequality to a maximizer gives \(M<190133/10000\), improving the
19.0136 endpoint by \(3/10000\).

## Weighted trace cover at 19.013

Use the same real product-capped class, with no rank restriction on
the original Gram, and suppose \(\eta=p_5(C)-19\ge650/50000=13/1000\).
The compression and skew theorem above give \(P=A(z_0)\),
\(W=A(w)\) and \(U=A(u)\) in the same leading SVD frame, with \(v\)
the common retained unit vector. The necessary ranges are
\(0<s<1/4,\ m<t\le1/2,\ t<r\le1-t,\ m\le2t-r,\ g>0\), and
\(0\le\Delta\le s-m\le1/16\). Here \(e=s^2=4-\lambda_1\),
\(m=\eta+4e,\ g=1-\eta-5e\),
\(\Delta=3+s-\|W\|_{\rm F}^2\),
\(X=(2t-r-m)/g\), \(V_*=(s-m-\Delta)/g\), and
\(b=|\langle z_0,u\rangle|\le\sqrt X\).
Since \(r>t\), \(m\le2t-r\) implies \(m<t\).

### Trace bound on the same retained corner

Write \(P=\operatorname{diag}(P_4,p_0)\) with \(P_4\) positive
diagonal, \(H=(W+W^T)/2\), and \(d=H_{00}\). The covariance and
\(w\perp z_0\) give
\[
\langle P_4,H_4\rangle_{\rm F}=\langle P,W\rangle_{\rm F}-p_0d=-p_0d.
\]
For a retained unit vector \(x\), let \(a=x^T P_4x\) and
\(D=\|P_4\|_{\rm F}^2\). Orthogonal projection of \(xx^T\) and
\(H_4\) off the line spanned by \(P_4\) gives
\[
 |x^TH_4x|\le \frac{a|p_0d|}{D}
    +\sqrt{1-a^2/D}\sqrt{\|H_4\|_{\rm F}^2-|p_0d|^2/D}.
\]
Use \(\sqrt{1-R}\le a\le1\), \(4-R\le D\le4\), and the
completion bound \(J\ge\|H_4\|_{\rm F}\). If \(B_{\rm edge}\)
bounds \(b_0\), then \(p_0^2\le8B_{\rm edge}^2/7\). With
\(D_0=\min(1,\Delta/(s-s^2))\) as above, \(d^2\le D_0\).
The resulting bound on the symmetric operator norm gives
\[
 j=\|Wv\|=\|W^Tv\|=\|H_4v\|\le
 J_{\rm tr}=\min\left(J,\frac{\sqrt{8B_{\rm edge}^2D_0/7}}{4-R}
                         +\frac{J\sqrt{3+R}}2\right).
\]
Use \(J_{\rm tr}\) in the paired Gram remainder and Schur denominator,
the paired upper bounds on the diagonal and mixed term, and both
transport estimates. All of these bounds use the same \(v\).
The fourth-value estimate uses the Frobenius cap \(J\).

### Weighted tail of the two projections

The third squared singular value of \(U\) is at least
\(a_*=\max(1-r,1+m-2t)\). The neighbor deficit \(r\) is the
largest of the three deficits outside the bottom pair. Any larger
deficit would give a second positive-edge neighbor. Also
\(\|U\|_{\rm F}^2\ge3+m\) and the top two squared singular values
are at most one, proving the other term of the maximum.
Let \(x_i=\sigma_i(U)^2\) for \(i\le3\), and let \(l_i,r_i\) be
the coordinates of \(v\) on the corresponding left and right
singular vectors. For \(a_*>t\), the tail of the shared diagonal
identity satisfies
\[
 \left|\sum_{i=1}^3\sqrt{x_i}\, l_i r_i\right|
 \le\frac{\sqrt{a_*}}{a_*-t}
       \sqrt{(\|Uv\|^2-t)(\|U^Tv\|^2-t)}
 \le\frac{\sqrt{a_*}}{a_*-t}(D_v-t).
\]
Indeed \(\sqrt{x}/(x-t)\) decreases for \(x>t\ge0\), with
derivative \(-(x+t)/(2\sqrt{x}(x-t)^2)\), so weighted
Cauchy–Schwarz with weights \(x_i-t\) gives the first inequality.
The arithmetic–geometric mean inequality gives the second one.
The same gap \(a_*-t\) bounds the selected projection's squared
distance by \((d_{\rm hi}-t)/(a_*-t)\). It is the projection of the
side selected by the whole-pencil transpose, as in the earlier test.
Use the weighted tail in the shared alignment numerator, with the same
downward bounds on \(\|P_Rv\|\) and \(\sqrt t\).

### Rotated compression for the fourth singular value

In the skew support write \(K=\kappa L\) with \(L^T=-L\) and
\(L^2=-I\), and let \(A_S\) be the symmetric compression of \(H\).
The inherited bounds give \(\kappa^2\ge1-\Delta/2\),
\(\|H\Pi\|_{\rm F}^2\le\Delta\), and
\(\sigma_{\min}(A_S+\kappa L)\ge1-\Delta\). Take the two
opposite-sign eigenvectors of the compression of \(H\) to the
orthogonal complement in the Schur estimate above. Their signed
diagonal block \(D_S\) has both magnitudes at least \(h_*\), and
the off-diagonal block \(F\) from these vectors into the skew
support has \(\|F\|_{\rm F}^2\le\Delta\).

Let \(\alpha=\operatorname{tr}(A_S)/2\),
\(A_0=A_S-\alpha I\), and \(O=(\alpha I-\kappa L)/\sqrt{\alpha^2+\kappa^2}\).
Since \(L A_0\) is symmetric and traceless in dimension two,
\(O(A_S+\kappa L)\) is symmetric with trace \(2\sqrt{\alpha^2+\kappa^2}\).
Its determinant is positive by the inherited determinant estimate
and \(\det O=1\), so it is positive definite with least eigenvalue at
least \(1-\Delta\). Left multiply the four-dimensional compression
by \(\operatorname{diag}(O,T)\), with \(T\) the diagonal matrix of
signs of \(D_S\), choosing either sign at zero. The symmetric part
has diagonal blocks \(O(A_S+\kappa L)\), \(|D_S|\), and off-diagonal
block \(G=(OF+FT)/2\). On each column \(f_i\) of \(F\),
\(\langle Of_i,f_i\rangle=\alpha\|f_i\|^2/\sqrt{\alpha^2+\kappa^2}\).
The square of the cosine factor is at most \(\Delta/2\) since
\(\alpha^2\le\Delta/2\) and \(\kappa^2\ge1-\Delta/2\).
Consequently
\[
 \|G\|_{\rm op}^2\le\|G\|_{\rm F}^2
 \le \tfrac12(1+\sqrt{\Delta/2})\|F\|_{\rm F}^2\le 3\Delta/5 ,
\]
using \(\Delta/2\le1/32<1/25\).
For block norms \(x,y\ge0\) the quadratic form is bounded below by
\(k_*x^2+h_*y^2-2\sqrt{3\Delta/5}\,xy\), with \(k_*=1-\Delta\).
The norm of an output bounds the inner product against the unit input
after the orthogonal left multiplication. Min–max on the four-space
therefore gives the earlier fourth-value formula with \(12\Delta/5\)
in place of \(4\Delta\) under the radical whenever the result is
positive. The replay uses this improvement only when the upper
endpoint for \(\Delta\) is at most \(1/16\).

### Directed arithmetic and coverage

Let \(N=50000\cdot2^k\), \(k=24\) or \(28\). A grid integer \(a\)
represents \(a/N\). For nonnegative integer \(n\) and \(d>0\),
\(\mathrm{ceil\_div}(n,d)=\lceil n/d\rceil\).
Writing \(j=\operatorname{isqrt}(n\mathbin{//}d)\) gives
\(dj^2\le n<d(j+1)^2\), so \(\mathrm{above\_root}(n,d)\)
returns \(j\) if equality holds on the left and \(j+1\) otherwise.
Integer floor and square root in the lower bounds round toward
\(-\infty\) and toward zero, respectively.

- The outer lower integer for \(e\) is \(s_l^2\mathbin{//}N\).
  The threshold numerator in grid units is exactly \(650(N/50000)\).
  Thus the energy and linear tests use lower \(e,m,\eta\).
  The two projection quotients decrease in \(e,\eta\) by the
  derivative tests above and increase in \(H\). The upper \(H\)
  inputs are \(\min(t_h,2t_h-r_l)\) and \(s_h-\Delta_l\).
  Use the positive denominator at the lower \(e,\eta\) pair
  and an upper root, capped by one, for each projection sine.
- For the trace, the integer border cap \(B\) is the minimum of
  \(N/8\), the ceiling of \((s_h^2-m_l^2)/(2m_l)\), and, when
  \(\Delta_h<s_l\), \(\Delta_h+\lceil\Delta_h^2/(2(s_l-\Delta_h))\rceil\).
  Each available term is an upper bound by monotonicity in the displayed
  endpoints. Here and in the remaining rounding formulas endpoints
  with subscripts are in grid units. The retained integer \(R_N\) is the
  sum of the ceilings of \(s_h^2/N\) and \(8B^2/(7N)\).
  It satisfies \(R_N/N\le1/16+1/56+2/N<1\).
  The inherited \(J_N\) is the smaller of the upward square root for
  \(R\) and the upward square root from concentration. Concentration
  rounds \(2s\Delta/(1-2s)\) up, rounds \(s-s^2\) down at \(s_l\),
  and subtracts the upward square root of the upper \(Q\).
  It divides by the resulting lower endpoint only if positive,
  rounds the mass up and clips at one. The sharper \(23/15\)
  weight rounds up and is used only when \(64R_N\le15N\).
- Put \(S=s_l-\lceil s_l^2/N\rceil\), a lower integer for \(s-s^2\)
  by monotonicity on \([0,1/4]\). The deleted-diagonal square cap
  \(D_N\) is \(\min(N,\lceil\Delta_h N/S\rceil)\) for \(S>0\)
  and \(N\) otherwise by contraction. The integer
  \(F_N=\mathrm{above\_root}(8B^2D_N,7N)\) bounds \(N|p_0d|\).
  The trace integer is the smaller of \(J_N\) and
  \(\lceil F_N N/(4N-R_N)\rceil+
    \lceil J_N\,\mathrm{above\_root}((3N+R_N)N)/(2N)\rceil\).
  The first denominator is a positive lower bound in grid units.
  Both products use nonnegative upper inputs and each quotient rounds up.
- For the weighted tail, \(A_N=\max(N-r_h,N+m_l-2t_h)\) is a
  lower bound on \(Na_*\). If \(A_N-t_h>0\), substitute the lower
  endpoint for \(a_*\) and the upper endpoint for \(t\) in the
  decreasing-in-\(a_*\), increasing-in-\(t\) ratio. After this
  substitution, round the root of \(A_N N\) up and the quotient
  \((d_N-t_l)\mathrm{above\_root}(A_N N)/(A_N-t_h)\) up, where
  \(d_N\) bounds \(ND_v\) from above. The distance integer is
  \(\mathrm{above\_root}((d_N-t_l)N^2,A_N-t_h)\), used only if
  less than \(N\). The square roots of \(N^2-\mathrm{distance}^2\)
  and \(t_lN\) round down. With their positive product as denominator,
  the shared alignment quotient has upper numerator
  \(N^2\) times the sum of the upper diagonal and tail integers, and
  rounds up. The unshared and unprojected quotients retain their landed
  directions. The projected \(\mathrm{err}\) and \(\mathrm{mix}\)
  round up the products of the upward \(\sqrt{t_h}\) with the upward
  distance and the residual cap respectively.
- For the rotated fourth value, the Weyl and border estimates supply
  a lower \(\mu\). The guard \(\mu_N^2>2\Delta_hN\) uses this lower
  integer and the upper \(\Delta_h\). On that region the Schur
  expression \(2\sqrt{\mu^2-\Delta}-\mu\) increases in \(\mu\)
  and decreases in \(\Delta\). Evaluate at these endpoints and
  round its root down. Use \(N-\Delta_h\) for the skew magnitude.
  The integer \(\lceil12\Delta_hN/5\rceil\) bounds the new
  coupling term in squared grid units, and \(4\Delta_hN\) is the
  earlier coupling term when the rotation guard fails. With the two
  lower diagonal entries fixed, round the full discriminant root up
  and the final half difference down. This lowers the smaller
  eigenvalue of the quadratic form used in the min–max bound.
  The angular comparison uses an upper \(\sqrt{t_h}\) and upper
  clipped sine sums, with the same argument \(\theta\) as the
  inherited fourth-value check.
- The paired predicate uses the landed rounding for its lower
  \(c_{\rm lo}\), upper \(q\), minor and transport with the new
  upper residual. Each mixed remainder uses nonnegative upper
  inputs. Rounding the square root of \(1-J_{\rm tr}^2\) down
  and the quotient by it up preserves the lower Schur difference.
  The terminal comparison uses its lower norm bound and checks the
  stationarity inequality exactly on the same upper pair used to
  round the transport right-hand side up.

The outer root is the closed box \([0,1/4]\times[0,1/2]\times[0,1]\).
The closed inner root for \(\Delta\) is \([0,s_h-m_l]\) in grid units
after the necessary domain tests. The replay first tries the
#2825 third-slice cuts numbered 0 through 5. On a remaining
\(\Delta\) interval with \(t_l>0\) and width at most \(1/512\),
rule 6 tries the rotated fourth-value angular test. Rule 7 tries
the trace and weighted-tail paired test on every child of the closed
\(b\) interval \([0,\overline{\sqrt X}]\). Both children include
their integer midpoint, so flooring a midpoint leaves no gap.
Inner limits of eight \(\Delta\) splits and six \(b\) splits along a
path leave unresolved boxes for outer refinement. Outer grid or split
limit exhaustion is an error. The accepted leaf count must equal one
plus the split count. The endpoint replay uses only the single Python
file and the Python standard library. Its predicates and input constants
are defined in that file.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --weighted-trace
python3 -IB experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --weighted-trace --reverse --bits 28
~~~

The reverse run visits upper outer children first on the finer grid.
Both runs give 34,613 outer splits and 34,614 leaves with identical
rule histograms. The cover excludes the entire closed region
\(\eta\ge13/1000\), including its endpoint. Applying it to a maximizer
gives \(19\le M<19013/1000\). This improves the #2825 strict upper
bound by \(3/10000\). The signed-octonion lower witness and scaling in
the product cap apply as above. The endpoint is a classical
argument with an integer replay.

## Combined weighted trace and diagonal cover at 19.0128

Set \(\eta_*=640/50000=8/625\). For every \(\eta\ge\eta_*\),
the scalar reduction above uses \(\eta>0\), and the weighted trace
identity, projection tail, and rotated compression apply on the
same necessary domain. The projection quotients use the same
monotonicity in \(\eta,e\), evaluated with this lower threshold.
R87 adds two estimates on the same retained unit vector \(v\),
using \(J_{\rm tr}\) for the common residual and \(J\) for the
rotated fourth singular value.

### Shared transverse diagonal budget

Let \(b=|z_0^Tu|\), orient \(u\) so that \(c=w^Tu\ge0\), and
write \(q^2=1-b^2-c^2\). The functional \(z\mapsto v^TA(z)v\)
has norm at most one and its coefficient on \(z_0\) is at least
\(\sqrt{1-R}\). Its squared norm on \(z_0^\perp\) is at most \(R\).
The coefficient on \(w\) has magnitude \(h=|v^TWv|\le j\le J_{\rm tr}\).
The remaining perpendicular part therefore has squared norm at most
\(R-h^2\). On a \(b\) interval, set \(K=1-b_{\rm lo}^2\) and use
the paired Gram lower bound \(c_{\rm lo}\) with \(c\ge c_{\rm lo}\).
Then \(c^2+q^2\le K\) and Cauchy–Schwarz gives
\[
 |v^TUv|\le b_{\rm hi}+ch+q\sqrt{R-h^2}\le b_{\rm hi}+\sqrt{KR}.
\]
If \(J_{\rm tr}^2\le R\) and \(J_{\rm tr}^2 K\le c_{\rm lo}^2 R\),
also use
\[
 |v^TUv|\le b_{\rm hi}+c_{\rm lo}J_{\rm tr}
             +\sqrt{(K-c_{\rm lo}^2)(R-J_{\rm tr}^2)}.
\]
The interval is excluded if \(K-c_{\rm lo}^2<0\). For \(K,R>0\)
and otherwise feasible inputs, replace \(q\) by \(\sqrt{K-c^2}\).
At fixed \(c\) the resulting transverse bound increases in \(h\)
up to \(c\sqrt{R/K}\), which is at least \(J_{\rm tr}\).
At \(h=J_{\rm tr}\) it decreases in \(c\) for
\(c\ge J_{\rm tr}\sqrt{K/R}\), which includes \(c_{\rm lo}\).
If \(K=0\) or \(R=0\), the transverse bound is zero, and so is the
guarded corner term whenever its guards hold. These estimates also
hold when \(R,J_{\rm tr}\) are replaced with outward upper caps.
Use their minimum with the earlier diagonal cap in both transport tests.

### Mixed remainder at the trace cap

Before taking uniform caps, the paired Gram argument gives
\(M_v-cj^2\le b_{\rm hi}j+q_{\rm hi}j\sqrt{R-j^2}\).
On \(0\le j\le\sqrt{R/2}\), the squared product \(j^2(R-j^2)\)
increases with \(j^2\). When \(2J_{\rm tr}^2\le R\), the following is
another upper bound on \(M_v-cj^2\).
\[
 T_{\rm new}=b_{\rm hi}J_{\rm tr}
         +q_{\rm hi}J_{\rm tr}\sqrt{R-J_{\rm tr}^2}.
\]
Use the minimum with the preceding remainder caps in the Schur
estimate for \(D_v\). For \(R>0\), the vector \((j,j\sqrt{(R-j^2)/R})\) has norm at most
\(\sqrt R\) because \(j^2(2-j^2/R)\le R\) for \(0\le j^2\le R\).
Cauchy–Schwarz against \((b_{\rm hi},q_{\rm hi}\sqrt R)\) gives
the correlated cap \(M_v-cj^2\le\sqrt{R(b_{\rm hi}^2+q_{\rm hi}^2R)}\).
For \(R=0\) the remainder is zero. The shared diagonal and all
of these remainder estimates apply to the same \(v,U,W\).

### Directed arithmetic and coverage

Use the grids and closed bisections of the weighted-only certificate.
The lower excess in grid units is \(640(N/50000)\). In the following
integer formulas \(b_l,b_h,c_l\) represent the outward endpoints
for \(b,c\), \(R_N\) is the retained upper integer, and \(J_N\)
is the trace residual upper integer. Define
\[
 K_2=N^2-b_l^2,\qquad R_2=R_N N,\qquad Q_2=K_2-c_l^2.
\]
An interval with \(Q_2<0\) is excluded by the coefficient Gram.
The Cauchy bound for the transverse diagonal in grid units is
\(\mathrm{above\_root}(K_2 R_2,N^2)\). When \(J_N^2\le R_2\) and
\(J_N^2 K_2\le c_l^2 R_2\), take its minimum with
\[
 \mathrm{ceil\_div}\!\left(c_l J_N+
       \mathrm{above\_root}(Q_2(R_2-J_N^2)),\,N\right).
\]
Then take the minimum with the earlier transverse cap and add \(b_h\).
When \(2J_N^2\le R_2\), the extra integer upper bound for the mixed
remainder is
\[
 \mathrm{ceil\_div}(b_h J_N,N)
 +\mathrm{ceil\_div}\!\left(
   \mathrm{above\_root}(Q_2)\,
   \mathrm{ceil\_div}(J_N\,\mathrm{above\_root}(R_2-J_N^2),N),\,N\right).
\]
The integer guards compare the exact rational caps represented by the
grid. All factors in the new upper bounds are nonnegative under their
guards, and each root and each division in these formulas rounds up. With
\(q_N=\mathrm{above\_root}(Q_2)\), the correlated cap in grid units is
\[
 \mathrm{above\_root}\!\left(R_N(b_h^2N+q_N^2 R_N),\,N^2\right).
\]
Take the minimum of the available remainder caps. The Schur
denominator uses the downward root of \(N^2-J_N^2\).
The inherited Schur, transport, and angular comparisons keep their
directed rounding.

The replay tests the inherited exclusions and rotated angle before
the combined paired Gram cuts. Both endpoints of the root box and
the two children of each split are included, with depth limits of
eight for \(\Delta\) and six for \(b\). An unresolved inner interval
requires outer refinement. Exhausting the outer budget or grid
resolution with an unresolved box fails the replay.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --combined
python3 -IB experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --combined --reverse --bits 28
~~~

Both runs use 43,784 outer splits and exclude all 43,785 leaves
with identical rule histograms. Exclusion of the entire closed
region \(\eta\ge8/625\) gives \(p_5(C)<19+8/625=11883/625\).
Applying this bound to a maximizer gives \(19\le M<11883/625\),
improving the weighted-only endpoint by \(1/5000\) and the #2825
endpoint by \(1/2000\). The replay certifies this classical bound.

## Transport by Frobenius projection at 19.0126

Set \(\eta_*=630/50000=63/5000\). The combined cover applies its
domain cuts, projection quotients, diagonal bound, and Schur bound at
this lower threshold. The following projection sharpens the mixed term
of the transport minor. All quantities refer to the same leading SVD
frame and actual collision slice.

Let \(y\) be a unit vector from either transport, \(y_4\) its retained
projection, and \(a=|\langle v,y\rangle|\). Write
\(B=H_4v\), identifying retained vectors with their zero extensions.
The common-vector relation is \(Wv=W^Tv=B\). For the symmetric matrix
\(Q=(vy_4^T+y_4v^T)/2\),
\[
 \langle y,B\rangle=\langle Q,H_4\rangle_{\rm F},\qquad
 \|Q\|_{\rm F}^2=(\|y_4\|^2+a^2)/2\le(1+a^2)/2.
\]
Let \(D=\|P_4\|_{\rm F}^2\). The retained deficit cap gives
\(4-R\le D\le4\) and \(\sqrt{1-R}\le\sigma_i(P_4)\le1\).
In particular \(\|P_4-I\|_{\rm op}\le R\), and hence
\[
 (a-R)_+\le|\langle P_4,Q\rangle_{\rm F}|\le a+R .
\]
For \(Q_\perp\), the Frobenius projection of \(Q\) off \(P_4\),
\[
 \|Q_\perp\|_{\rm F}^2
 \le (1+a^2)/2-(a-R)_+^2/4
 \le 1/2+a^2/4+aR/2 .
\]
The last step uses \((a-R)_+^2\ge a^2-2aR\).
The projected part of \(H_4\) has Frobenius norm at most \(J\).
The parallel part uses \(\langle P_4,H_4\rangle_{\rm F}=-p_0H_{00}\).
Take \(T\ge |p_0H_{00}|/(4-R)\). Splitting the inner product into
these two parts and using the common-vector norm bound gives
\[
 |\langle y,B\rangle|\le
 L(\alpha):=\min\{J_{\rm tr},\,
 T(\alpha+R)+J\sqrt{1/2+\alpha^2/4+\alpha R/2}\},
 \qquad a\le\alpha<1.
\]
The expression inside the minimum is increasing in the nonnegative
alignment cap \(\alpha\).

For the projected transport write \(U^Ty=\sqrt t(pv+z)\),
with \(0\le p\le1\) and \(\|z\|\le\delta_U\). Its mixed term is at
most \(\sqrt t L(\alpha)+\sqrt t\delta_U\|W^Ty\|\).
For the other choice of \(y\), write \(U^Ty=b_Uv+z\), where
\(b_U=\|Uv\|\) and \(\|z\|\le\mathrm{err}\). The mixed term is at
most \(b_U L(\alpha)+\mathrm{err}\|W^Ty\|\).
Both bounds follow from \(Wv=B\) and Cauchy–Schwarz on the remainder.
They also hold after transposing the whole pencil since \(P_4,H_4,B\)
are preserved. The min–max lower bound on \(\|W^Ty\|\) still uses
\(J_{\rm tr}\).

The threshold integer is \(630(N/50000)\). Use the trace numerator
\(\tau_N\) from the weighted cover and
\(T_N=\mathrm{ceil\_div}(\tau_N N,4N-R_N)\).
For the integer alignment cap \(A_N<N\), round the radical and
the mixed coefficient up by taking
\[
 \begin{aligned}
 F_N&=\mathrm{above\_root}\!\left(
 N^2/2+\mathrm{ceil\_div}(A_N^2,4)
      +\mathrm{ceil\_div}(A_N R_N,2)\right),\\
 L_N&=\min\{J_{{\rm tr},N},\,
   \mathrm{ceil\_div}(T_N(A_N+R_N),N)
   +\mathrm{ceil\_div}(J_N F_N,N)\}.
 \end{aligned}
\]
Here \(J_N\) is the Frobenius cap in grid units before the weighted
trace reduction, and \(N^2/2\) is an integer. In the two transport
branches multiply \(L_N\) by the upward \(\sqrt{t_h}\) and the
upward square root of the Schur cap, respectively, rounding each
product up. The lower bound on the transported norm, the
stationarity guard, and the strict exclusion comparison use the
inherited arithmetic. A transport branch with \(A_N\ge N\) gives
no exclusion.

## Orthogonal transport covers at 19.0125 and 19.01248

Use the same Frobenius projection estimate \(L(\alpha)\) and the
combined Schur remainder and diagonal caps. The refined covers take
\(\eta_*=625/50000=1/80\) and \(\eta_*=624/50000=39/3125\).
The scalar and combined cover estimates apply at both positive
thresholds. The trace argument uses
\(g=1-\eta-5e\ge1-s-e>0\) since \(m\le s\). The projection quotient
\((H-\eta-4e)/(1-\eta-5e)\) increases in \(H\) and decreases in
\(\eta,e\) on the required domain. The derivative numerators
\(H-1+e\) and \(5H-4-\eta\) are negative for \(H\le1/2\),
\(0\le e\le1/16\), and \(\eta\ge\eta_*\).
Lowering \(\eta\) to \(\eta_*\) and \(e\) to the squared lower
\(s\) endpoint rounded down preserves positivity of the denominator.
The energy test also uses these lower values. All transport quantities
refer to the same leading SVD frame and actual collision slice.

### Mixed transport term and unprojected variance

Write \(U^Ty=\beta_yv+z\), \(z\perp v\). In the projected branch
\(|\beta_y|\le\sqrt t\) and \(\|z\|\le\sqrt t\,\delta_U\), from the
normalized bottom-space projection. In the unprojected branch
\(\beta_y=\|Uv\|\) and \(z=U^Ty-\beta_y v\). Put \(x=\|W^Ty\|\)
and \(k=|\langle y,B\rangle|\). The component of \(W^Ty\) along \(v\)
has magnitude \(k\), so \(0\le k\le x\le1\). With upper bounds
\(A\ge|\beta_y|\), \(E\ge\|z\|\), and \(K\ge k\), one has
\[
 \langle U^Ty,W^Ty\rangle
 \le Ak+E\sqrt{x^2-k^2}
 \le Ex+Ak-Ek^2/2 .
\]
For \(x>0\), the last step follows from
\(x-\sqrt{x^2-k^2}=k^2/(x+\sqrt{x^2-k^2})\ge k^2/2\).
For \(x=0\) both \(x\) and \(k\) vanish.
When \(A\ge EK\), the quadratic \(Ak-Ek^2/2\) increases on \([0,K]\),
so use the constant \(AK-EK^2/2\). Otherwise use \(AK\), with
the same linear term \(Ex\). Whole-pencil transposition preserves
\(P_4,H_4,B\), and the min–max lower bound on \(x\) uses \(J_{\rm tr}\).

For the unprojected branch put \(a_2=\|Uv\|^2\), let \(d\) be the
outward Schur upper bound on \(a_2\), and set \(l=t_{\rm lo}>0\).
The spectral bound above gives
\(\|z\|^2\le(1-a_2)(a_2-t)/a_2\) for \(t\le a_2\le d\le1\).
Replacing \(t\) by \(l\) gives a function with derivative
\(-1+l/a_2^2\). If \(d^2\le l\), this derivative is nonnegative
on \([l,d]\), so \((1-d)(d-l)/d\) is an upper bound on the
variance. Take the minimum with the inherited error cap.

### Directed arithmetic and strict exclusion

For the orthogonal-error test let \(\mathcal A_N\) be the upward
root bound in grid units on \(|\beta_y|\), using \(t_h\) and \(d\)
in the projected and unprojected branches, respectively.
Let \(E_N\) be the upper grid error integer and \(K_N=L_N\).
If \(\mathcal A_N N\ge E_N K_N\), round the mixed constant up as
\[
 \mathrm{ceil\_div}\!\left(2\mathcal A_N K_N N-E_N K_N^2,\,2N^2\right).
\]
Otherwise round \(\mathcal A_N K_N/N\) up. For the unprojected
error use the guard \(D^2\le L N\) for \(D=Nd\), \(L=Nl>0\).
Under it, cap \(E_N\) further by
\(\mathrm{above\_root}((N-D)(D-L)N,D)\).
The lower norm bound and the strict transport exclusion retain
their directed rounding. The stationarity guard uses the same upper
\(E_N\) as the linear term in the terminal comparison.
A transport branch with alignment cap \(A_N\ge N\) gives no exclusion.

The closed outer root is \([0,1/4]\times[0,1/2]\times[0,1]\).
The closed \(\Delta\) and \(b\) roots use the outward bounds described
above, with path depths eight and six. Both children contain their
common midpoint. The necessary domain includes the actual strict
inequalities \(r>t\) and \(t>m\). All threshold comparisons include
\(\eta=\eta_*\), and a decisive energy or transport comparison
requires strict separation. An unresolved inner interval forces
outer refinement. A successful run exhausts the outer stack with
one more excluded leaf than splits. Grid and budget exhaustion
raise errors.

### Exact finite coverage

The grid is \(N=50000\cdot2^{24}=838860800000\) in these runs.
Each excess threshold is represented exactly as an integer. The
table counts excluded outer leaves after both inner covers have
resolved wherever required.

| Excess threshold \(\eta_*\) | Strict upper bound on \(M\) | Grid threshold \(N\eta_*\) | Outer splits | Excluded leaves | Unresolved leaves |
| --- | --- | ---: | ---: | ---: | ---: |
| \(630/50000\) | \(95063/5000=19.0126\) | 10569646080 | 42,230 | 42,231 | 0 |
| \(625/50000\) | \(1521/80=19.0125\) | 10485760000 | 49,274 | 49,275 | 0 |
| \(624/50000\) | \(59414/3125=19.01248\) | 10468982784 | 51,408 | 51,409 | 0 |

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --cross-frame
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --transport --reverse --bits 24 --limit 120000
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --final --reverse --bits 24 --limit 120000
~~~

The commands use only the Python standard library and report exact
rule histograms. Labels 0 and 1 count the outer domain and energy
exclusions. The other labels are two plus the bitmask of the
\(\Delta\)-child rules. The no-flag suite includes these three covers
along with the earlier weighted and combined covers and the #2825
checks.

The last cover excludes the entire region \(\eta\ge39/3125\),
including equality. Compactness and continuity give \(M<59414/3125\)
and the signed-octonion witness gives \(M\ge19\). Whether \(M=19\)
remains open.

## Linear stability and closed skew-loss cover at 19.01

Use the [linear stability theorem](flat-product-five-by-five-linear-stability.md)
from #2882, merge `3a007bd901ac44049fc9928de150a9b30940fa80`.
For \(0\le d\le1/100\), \(\lambda_4\ge4-d\) implies
\(\lambda_5\le2+58d\). In the super-19 branch, \(x=\lambda_5-3\ge m>0\),
so \(d=1/100\) gives \(\lambda_4<399/100\). Since the first three
eigenvalues are at most \(4-e\), the necessary condition becomes
\[
x>\eta+3e+1/100,\qquad m\le x\le\min(s-\Delta,2t-r).
\]
For a closed box put \(q_{\rm hi}=\min(t_{\rm hi},2t_{\rm hi}-r_{\rm lo})\).
The direct cut checks that the maximum of
\(\min(s-\Delta_{\rm lo},q_{\rm hi})-3s^2\) on the closed \(s\) interval
is at most \(\eta_*+1/100\). The endpoints, kink, and vertex \(s=1/6\)
suffice. Use \(\Delta_{\rm lo}=0\) for the outer cut.

For a unit slice of energy at most \(3+H_{\max}\), the squared projection
onto the leading four coefficient directions is at most
\[
\frac{H_{\max}-x}{1+\eta+3e-2x}.
\]
Indeed the bottom eigenvalue is \(3+x\) and
\(\lambda_4\ge19+\eta-3(4-e)-(3+x)\).
The denominator is positive since \(x\le s<1/4\).
At \(x\le H_{\max}\le1/2\), the quotient decreases as \(\eta,e,x\)
increase, with \(x\)-derivative numerator \(2H_{\max}-1-\eta-3e\).
Use \(\eta_*,e_{\rm lo}=\lfloor Ns_{\rm lo}^2\rfloor/N\), and
\(L_*=\max(\eta_*+4e_{\rm lo},\eta_*+3e_{\rm lo}+1/100)\).
The two energy caps \(q_{\rm hi}\) and \(s_{\rm hi}-\Delta_{\rm lo}\)
give upper projection bounds for the collision slice and \(W\).
Retain the earlier upper bound on the collision projection as well.
In paired Gram transport, the collision energy is at least \(3+x\),
so the lower bound \(1+m-2t_{\rm hi}\) for its third squared singular
value may use \(L_*\) in place of \(m\).

### Joint diagonal and skew loss

Keep the leading SVD frame, the maximizing edge \((i,0)\), and its
weighted completion. Write \(W=H+K\), let \(\kappa\) be the repeated
singular value of \(K\), and put \(\xi=2(1-\kappa^2)\), \(S=s-e\).
Then \(\|H\|_{\rm F}^2=1+s-\Delta+\xi\).
All positive corrections meet index \(0\), and their directed mass
is at most \(2(1-M_{00})\). The completion bound and
\(F_0\le S\) therefore give
\[
 \Delta\ge\xi+S-F_0(1-M_{00})\ge\xi+S H_{00}^2 ,
\]
using \(H_{00}^2=d_0 L_{00}^2\le M_{00}\).
In particular \(\xi\le\Delta\). Also, for \(\rho=s-\Delta+\xi\),
\[
 \rho-e\le F_0=\sqrt{h_0+b_0^2}-b_0-h_0
     \le\sqrt{e+b_0^2}-b_0-e.
\]
The last inequality uses \(h_0\le e<1/16\) and \(b_0\le1/8\), on
which the expression increases in \(h_0\). Since \(\rho\ge x>0\),
squaring gives \(b_0\le(e-\rho^2)/(2\rho)\).

Cover \(\xi/\Delta\) by the two closed bins \([0,1/2]\) and \([1/2,1]\).
At \(\Delta=0\), use \(\xi=0\) in both. In a bin \([\alpha,\beta]\)
put \(B=(1-\alpha)\Delta\), \(U_*=\beta\Delta\). Then
\[
 D=B/S\ge H_{00}^2,\quad
 b_{\max}=\min\!\left(1/8,B+\frac{B^2}{2(s-B)}\right)\ge b_0,\quad
 E=1+s-B\le\|H\|_{\rm F}^2.
\]
Here \(\rho\ge s-B\ge x\). Use \(R=e+8b_{\max}^2/7\) and \(J=\sqrt R\)
for the retained corner. Its trace identity in the same frame gives
\(\tau=\sqrt{8b_{\max}^2D/7}/(4-R)\) and the common norm bound
\(j\le\min(J,\tau+J\sqrt{3+R}/2)\).

### Fourth singular value and exact replay

When \(E>D+R\), compression to the symmetric border plane and
interlacing give both signed eigenvalue magnitudes of \(H\) at least
\[
 \mu=\frac{\sqrt{2E-(\sqrt D+J)^2}-\sqrt D-J}{2}
\]
where the radical is defined and \(\mu>0\). The squared border norm
is at least \((E-D-R)/2\). Substituting the two upper diagonal
magnitudes in the two-by-two signed eigenvalue estimates gives the
displayed formula.

The average of \(W^TW\) and \(WW^T\) bounds \(H^2-K^2\) by \(I\).
Thus the squared Frobenius norm of \(H\) on the skew support is
at most \(\xi\le U_*\). The skew block determinant and the
complement Schur estimate above apply with \(U_*\) replacing \(\Delta\)
and give \(k=1-U_*\) and \(h=2\sqrt{\mu^2-U_*}-\mu\) under \(\mu^2>2U_*\).
For the rotated compression write the skew-support symmetric block
as \(\gamma I+B_S\) with \(B_S\) traceless. With \(z=\sqrt2|\gamma|\),
the cross block before rotation has squared Frobenius norm at most
\(U_*-z^2\). The column norm calculation for the rotated block \(G\) gives
\[
4\|G\|_{\rm op}^2\le 2(U_*-z^2)(1+z/\sqrt{2-U_*})
 \le 2U_*+\frac{U_*^2}{2(2-U_*)}.
\]
The first inequality uses \(\kappa^2\ge1-U_*/2\), and the second drops
the negative cubic term and completes a square. The least eigenvalue
of the resulting two-by-two lower quadratic form yields
\[
 \sigma_4(W)\ge\frac{k+h-\sqrt{(k-h)^2+2U_*+U_*^2/[2(2-U_*)]}}2
\]
when the right side is positive.

Use the same integer grid and the same closed outer, \(\Delta\), and
\(b\) subdivisions as at 19.01248. In each bin round \(B,U_*,D,R,J,\tau\)
and the common norm cap up. Use \(\max(L_*,s_{\rm lo}-B_{\rm hi})\)
as the lower denominator factor for the \(b_{\max}\) cap. Round
\(S,E,\mu,h\) and the fourth-value bound down. The expression for
\(\mu\) decreases in \(\sqrt D+J\) and increases in \(E\).
On the guarded domain, \(h\) increases in \(\mu\) and decreases in
\(U_*\). The least eigenvalue increases with both diagonal entries
and decreases with the coupling cap. Round the coupling cap and its
radical up. A failed guard leaves the bin unresolved.

Apply the direct stability cut before the earlier inner rules.
For an unresolved \(\Delta\) cell of width at most \(1/512\) with
\(t_{\rm lo}>0\), both skew-loss bins must pass a strict fourth-value
angle cut or a complete closed \(b\) cover using the existing
cross-frame and orthogonal transport tests. A surviving bin forces
further subdivision. The inner mask labels the direct stability cut
with rule 0 and the two-bin cut with rule 7.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --stability --reverse --bits 24 --limit 100000
~~~

At \(\eta_*=1/100\), the grid threshold is 8,388,608,000.
The replay excludes all 27,138 leaves after 27,137 outer splits.
It covers equality at the threshold and gives \(M<1901/100\).
At product cap \(1/25\), the resulting strict bound is \(1901/2500\).
The analytic inequalities are classical, with an exact integer check
of the finite cover.

## Geometric and averaged signed cover at 19.0068

### Fourth-eigenvalue obstruction

Suppose \(\lambda_4\ge 255/64\) and set \(d_0=1/64\).
The determinant is odd on the leading four-dimensional coefficient
space, so some unit reference \(a\) there has a singular matrix.
Its squared Frobenius norm is at least \(4-d_0\), hence its rank is
four. In a common SVD frame \(A(a)=\operatorname{diag}(D,0)\),
\(P=I-D^2\succeq0\), \(\operatorname{tr}P\le d_0\), and
\(\|I-D\|\le .008\). Matrix norms without subscripts are operator
norms. Finite decimals denote exact rationals.

The zero last-diagonal condition on the leading space orthogonal to
\(a\) leaves at least a plane. For a unit direction \(q\) on its circle
write \(A(q)=\left(\begin{smallmatrix}U&b\\ k^T&0\end{smallmatrix}\right)\)
and \(U=S+K\) with \(S^T=S,\ K^T=-K\). The coefficient Gram minor at
a unit \(v\in\mathbb R^4\) gives
\[
 |\langle Dv,Uv\rangle|^2\le
 (1-\|Dv\|^2)(1-\|Uv\|^2-|k^Tv|^2).
\]
Thus \(\|S\|\le\sqrt{d_0}+.008=.133\).
For \(z>0\) put \(d=\|b\|^2,\ \beta_z=1+z(1-d)\),
\(D_b=Dbb^TD\), and \(U_b=U^Tbb^TU\).
Taking the last-diagonal Schur complements of the right contraction
deficits of \(A(a)\pm\sqrt z A(q)\), averaging and dividing by \(z\) gives
\[
 F_z=I-U^TU-kk^T+P/z-(D_b+zU_b)/\beta_z\succeq0.
\]
We have \(\|D_b-bb^T\|\le2(.008)d\) and \(d(1-d)\le1/4\), so
\(\|bb^T-D_b/\beta_z\|\le 2(.008)+z/4\).
At \(z=1/4\), drop \(zU_b/\beta_z\) and average the resulting bound
with its counterpart for the transposed pencil. The identity
\((U^TU+UU^T)/2=K^TK+S^2\) gives
\[
 T_0=K^TK+bb^T+kk^T\preceq (1+.141)I,\qquad
 \operatorname{tr}T_0\ge 4-d_0-4(.133)^2 .
\]

Choose \(q\) at a zero of the odd volume coefficient
\(b^\flat\wedge k^\flat\wedge\omega_K\), where
\(\omega_K(v,w)=v^TKw\). For independent borders their common
orthogonal complement is a two-plane \(V\) where the compression of
\(K\) vanishes. For dependent borders, choose a unit \(v_1\) in their
common orthogonal complement and a unit \(v_2\) there orthogonal to
\(v_1,Kv_1\). Their span serves as \(V\). Put
\(\rho=d_0+4(.133)^2+2(.141)\).
The trace of \(T_0\) on \(V\) is the squared Frobenius norm of the
cross block of \(K\), at least \(2-\rho\). The opposite block has
the same norm, and the two singular squares of \(K\) occur in pairs
and are at most one. Thus \(\sigma_{\min}(K)^2\ge1-\rho\) and
\(\sigma_{\min}(K)\ge .794\). The Gram minor now gives
\(\|S\|\le\sqrt{d_0[1-(.794-.133)^2]}+.008\le .102\) and
\(\epsilon=\|I-U^TU\|=\|I-UU^T\|\le1-(.794-.102)^2\le .522\).

Since \(UU^T+bb^T\preceq I\), \(d\le\epsilon<1\). The Schur complement at
\(A(q)\) gives
\[
 F_\infty=I-U^TU-kk^T-U_b/(1-d)\succeq0,\qquad
 \operatorname{tr}F_\infty\le d_0+d(\epsilon-d)/(1-d),
\]
using \(\|A(q)\|_F^2\ge4-d_0\) and \(b^TUU^Tb\ge(1-\epsilon)d\).
Subtracting \(F_z\) gives
\(F_\infty-F_z+P/z=(D_b-U_b/(1-d))/\beta_z\).
On \(b/\sqrt d\) for \(d>0\), the form of \(D_b\) is at least
\((1-d_0)d\) and that of \(U_b\) is at most \(d\|S\|^2\).
By the trace upper bound and \(F_z\succeq0\), common upper bounds
\(B,L,H\) on the border squares, \(\epsilon,\|S\|\) exclude \(d\ge h>0\) if
\[
 1-d_0-\frac{H^2}{1-B}>
 (1+z(1-h))\left[\frac{d_0(1+1/z)}h+\frac{L-h}{1-h}\right].
\]
Here \(B\le L<1\) and \((L-d)/(1-d)\) decreases. The transpose gives
the same test for the other border. A successful step updates
\(B=h,\ L=\min(L,d_0+2h)\), and the Gram minor bounds \(\|S\|\)
by \(\sqrt{d_0(d_0+h)}+.008\) because
\(\operatorname{tr}(I-U^TU-kk^T)\le d_0+h\).
Start with \(B=L=.522,\ H=.102\), and use
\((z,h,H_{\rm new})=(.5,.19,.065),(.625,.135,.057),(.75,.104,.052),(.75,.09,.049),
(.75,.084,.048),(.75,.081,.047),(.75,.079,.047),(.75,.078,.047)\).
These give \(\epsilon\le1373/8000,\ \|S\|\le .047\).
The skew orthogonal polar factor \(J\) of \(K\) has
\(\|J-U\|\le1-.9089+.047=.1381\), since
\(I-K^TK\preceq(\epsilon+\|S\|^2)I\) and
\((.9089)^2\le1-1373/8000-(.047)^2\).

Among the remaining three coefficient directions choose a unit slice
whose retained block \(T\) has skew part commuting with \(J\).
The projection \(K'\mapsto(K'+JK'J)/2\) of skew matrices lands in
the two-dimensional anticommuting space. In the frame of two
quarter-turns its diagonal blocks vanish and its off-diagonal block
is symmetric traceless. Thus the projection has a kernel in the
remaining coefficient space. For the selected \(T\), the symmetric
part of \(J^TT\) contains \(J^T\operatorname{skew}T\), orthogonal
to \(\operatorname{sym}(J^T\operatorname{sym}T)\) because one
commutes and the other anticommutes with \(J\). It follows that
\(\|T\|_F^2\le\|\operatorname{sym}T\|_F^2+\|\operatorname{sym}(J^TT)\|_F^2\).
Uniform averaging over the twelve vectors \(v=(e_i\pm e_j)/\sqrt2,\ i<j\)
gives \(\mathbb E vv^T=I/4\) and
\(\mathbb E(v^TNv)^2=((\operatorname{tr}N)^2+2\|\operatorname{sym}N\|_F^2)/24\).
The two Gram minors bound the summed mean square of
\(\langle Dv,Tv\rangle,\langle Uv,Tv\rangle\) by
\((d_0+1373/8000)/4\). Replacing \(D,U\) by \(I,J\) changes the
pair's \(L^2\) norm by at most \(\sqrt{(.008)^2+(.1381)^2}\|T\|_F/2\).
Since \(3[(.008)^2+(.1381)^2]<(6/25)^2\), the fourth moment gives
\((19/25)\|T\|_F\le\sqrt{3(d_0+1373/8000)}\).
The last row and column have squared norms at most one each. Hence
\(\lambda_5\le2+3(d_0+1373/8000)/(19/25)^2=34339/11552<3\).

In the super-19 branch \(x\ge m>0\), so \(\lambda_4<255/64\).
Together with \(\lambda_4\ge4+\eta+3e-x\) this gives
\(x>\eta+3e+1/64\). Use \(1/64\) in both direct cuts and in the
skew-loss floor \(L_*\) in place of \(1/100\). The existing projection,
completion and third-singular-square bounds apply with the larger floor.

### Averaged signed transport

Use the collision slice \(U=A(u)\), witness \(W=A(w)\), and retained
unit vector \(v\) with \(Wv=W^Tv=B\). Orient \(c=\langle u,w\rangle\ge0\).
For \((S_i,V_i)=(U^T,W^T),(U,W)\) take \(b_i=\|S_i^Tv\|\),
\(y_i=S_i^Tv/b_i\) and \(S_i y_i=b_iv+e_i\) with \(e_i\perp v\).
Let \(D,h,X^2,A^2,M_0\) be the means of \(b_i^2,\|e_i\|^2,
\|V_i y_i\|^2,\langle v,V_i y_i\rangle^2,
b_i\langle v,V_i y_i\rangle\), respectively.
Averaging the two PSD coefficient Gram deficits and applying
Cauchy–Schwarz gives
\[
 c\le M_0+\sqrt h\sqrt{X^2-A^2}+\sqrt{1-D-h}\sqrt{1-X^2},
 \qquad M_0^2\le DA^2,\quad A\le j=\|B\|.
\]
The anchor minor gives \(D\le D_+\).
The signed main term is \(M_0=\langle B,(U+U^T)v/2\rangle\).
The transverse functional \(z\mapsto\langle B,\operatorname{sym}A(z)v\rangle\)
has norm at most \(j\sqrt R\) and takes value \(j^2\) at \(w\).
Decomposing \(u\) along the reference, \(w\) and their orthogonal
complement gives the upper cap \(m_0\) on \(M_0\) by adding the
upper bound on \(j^2\) to the existing mixed remainder.

For \(0<t_0\le t\) let \(C_0=1-t_0\). The spectrum of \(S_i S_i^T\)
lies in \([t_0,1]\). Applying \((Z-t_0 I)(I-Z)\succeq0\) to
\(Z=S_i S_i^T\) bounds
\(\|e_i\|^2\le (1-b_i^2)(b_i^2-t_0)/b_i^2\le (C_0/t_0)(b_i^2-t_0)\).
Hence \(D\ge t_0+t_0h/C_0\) and \(h\le H=C_0(D_+-t_0)/t_0\).
When \(D_+^2\le t_0\), concavity and monotonicity of the sharper
expression give \(H=(1-D_+)(D_+-t_0)/D_+\).
The alignment cap \(\alpha\) on \(|\langle v,y_i\rangle|\) divides
the diagonal cap on \(|\langle v,Uv\rangle|\) by \(\sqrt{t_0}\).
Each plane spanned by \(v,y_i\) meets the leading four singular
directions of \(V_i\), so for \(\alpha<1\) the triangle inequality
gives \(X\ge x_0=\sqrt{\max(0,\sigma_4(W)^2-j^2)}\sqrt{1-\alpha^2}-\alpha j\).

The first signed test uses \(1-D-h\le C_0\) and
\(\sqrt{X^2-A^2}\le X\). The projected test uses \(S_i^TP_iv/
(\sqrt t\|P_iv\|)\) for \(P_i\) the least singular space of \(S_i S_i^T\).
With the three larger singular squares at least \(a_*>t\) and
\(d=D-t\), the mean projection loss is at most \(d/(a_*-t)\)
and the mean squared tail at most \(a_*d/(a_*-t)\).
The signed main term gains at most \(j\sqrt{a_*d/(a_*-t)}\)
in the upper bound, and the new error has mean square at most
\(td/(a_*-t)\). The alignment uses the opposite complementary
projection on each tail, so by AM–GM its correction is at most
\(d\sqrt{a_*}/(a_*-t)\) before dividing the diagonal cap plus
correction by \(\sqrt t\sqrt{1-2d/(a_*-t)}\).
Use \(a_*=\max(1+L_*-2t_{\rm hi},1-r_{\rm hi})\) as the lower floor.
Both tests bound the outward expression \(EX+\sqrt{C_0}\sqrt{1-X^2}\)
at \(x_0\) when it lies on the descending side.

The coupled tests use \(1-D-h\le C_0-\gamma h\) for
\(\gamma=1\) or \(1/C_0\). For outward \(J_0\ge A\), set
\(d_H=C_0-\gamma H\). Require \(J_0<x_0\le1,\ d_H\ge0\) and
\(d_H(x_0^2-J_0^2)\ge\gamma^2H(1-x_0^2)\).
The guard makes the radical sum nonincreasing in \(X^2\ge x_0^2\)
for fixed \(h,A\), and at \(X=x_0\) nondecreasing in \(h\le H\).
Both conclusions follow by differentiation and continuity. The cap
is \(m_0+\sqrt H x_0+\sqrt{d_H(1-x_0^2)}\).
Under \(m_0^2(D_++H)\le D_+^2x_0^2\), use
\(\sqrt{x_0^2-m_0^2/D_+}\) in place of \(x_0\) in the first radical
term, by \(M_0^2\le D_+A^2\) and monotonicity of
\(z+\sqrt H\sqrt{x_0^2-z^2/D_+}\) up to \(m_0\).
The first coupled test uses the equivalent guard
\(C_0x_0^2\ge(C_0-H)J_0^2+H\) with \(H<C_0\), including \(x_0=J_0\).

The replay rounds \(H,J_0,D_+,m_0\) upward and \(x_0,c\) downward.
For \(\gamma=1/C_0\) the exact deficit is \((b^2-Nh_g)/(Nb)\)
with \(b=N(1-t_0)\) and \(h_g=NH\). Use that fraction in the guard
and upward root. The optional longitudinal correction floors its
subtracted squared term. The comparison against the lower bound on
\(c\) is strict.

### Closed-cell replay

The excess threshold is \(17/2500\), or 5,704,253,440 grid units at
\(N=50000\cdot 2^{24}\). The outer closed root is
\([0,1/4]\times[0,1/2]\times[0,1]\). Loss intervals start at
\([0,s_{\rm hi}-m_*]\) with depth cap eight. The skew-loss
absolute overlap intervals start at zero with depth cap six.
Both children include the shared midpoint, and each accepted cover
closes its full starting interval.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --geometric --bits 24 --limit 80000
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --geometric --reverse --bits 24 --limit 80000
~~~

Both traversals give 47,519 splits, 47,520 closed leaves and zero
unresolved cells. The SHA-256 of the compact JSON array of sorted
integer leaf coordinates and rule codes is
693347d67cbdbda59d2fd679ac29a53e39f236f18854f054941690a247744610.
The closed cells exclude equality at the challenged endpoint, giving
\(M<47517/2500\) at cap one and \(M<47517/62500\) at cap \(1/25\).
The sharp value and feasibility above 19 remain open.

## Collision cover at 19.006

### Sharper fourth-eigenvalue obstruction

The R101 collision-band argument gives the following implication on
the full real contractive pencil:
\[
 \lambda_4\ge7957/2000 \quad\Longrightarrow\quad
 \lambda_5\le5128/1721<3.
\]
Use the odd determinant and odd wedge in the preceding obstruction
with \(d_0=43/2000\), \(\|I-D\|\le .011\), \(\|S\|\le .158\) on
the circle and \(z=3/10\). The upper bound on \(T_0\) is
\((1+\beta)I\) with \(\beta=d_0/z+z/4+2(.011)=253/1500\).
At the wedge zero, \(1-d_0-4(.158)^2-2\beta\ge(.735)^2\).
The coefficient Gram minor then gives
\(\|S\|\le .131\) and \(\|I-U^TU\|\le .636\), using
\(\sigma_{\min}(U)\ge .735-\|S\|\).
Starting from \(B=L=.636,\ H=.131\), the same strict Schur test
gives the following updates, now using .011 in the bound on
\(\|S\|\).

| \(z\) | \(h\) | New \(H\) |
|---:|---:|---:|
| .450 | .302 | .095 |
| .450 | .280 | .092 |
| .450 | .249 | .088 |
| .500 | .213 | .083 |
| .550 | .179 | .077 |
| .650 | .153 | .073 |
| .700 | .137 | .070 |
| .750 | .128 | .068 |
| .750 | .123 | .067 |
| .750 | .120 | .067 |
| .750 | .119 | .066 |

In particular \(\operatorname{tr}(I-U^TU)\le .2595\), from
\(\|A(q)\|_F^2\ge4-d_0\) and the two border bounds. Write
\(K=JQ\) with \(J\) skew orthogonal and \(Q\) positive, commuting
with \(J\). The identity used for \(T_0\) gives
\(Q^2\succeq (1-.2595-(.066)^2)I\), so \(Q\succeq .856I\).
Also \(D\succeq .989I\).

As before, choose a unit direction orthogonal to the two references
whose retained block \(T=S_T+K_T\) has skew part commuting with \(J\).
Then \(P_T=J^TK_T\) is symmetric and
\(\|P_T\|_F=\|K_T\|_F\). At a fixed retained unit vector \(v\), average
each mixed Gram entry with its counterpart for the transposed pencil.
The resulting symmetric matrices are
\[
 N_D=\operatorname{sym}(D S_T),\qquad
 N_U=\operatorname{sym}(S S_T+Q P_T).
\]
In an eigenbasis of \(D\) or \(Q\) the corresponding symmetrized
product scales each entry of a symmetric matrix by the mean of two
eigenvalues. With \(a=\|S_T\|_F\) and \(b_T=\|P_T\|_F\),
\[
 \|N_D\|_F\ge .989a,\qquad
 \|N_U\|_F\ge\max(0,.856b_T-.066a).
\]
For \(\mu=18/25\), the sum of the squared lower bounds is at least
\(\mu(a^2+b_T^2)\). In the nonnegative branch the relevant two-by-two
form has diagonals \((.989)^2+(.066)^2-\mu,\ (.856)^2-\mu\) and
off-diagonal \(-(.066)(.856)\), with positive diagonals and determinant.
In the other branch use
\((.989)^2\ge\mu(1+(.066/.856)^2)\).

For \(G=D,U\) the Gram deficit on the compressed pencil bounds the
square of the right mixed entry by the product of the right
diagonal deficits. The left counterpart uses the transposed pencil.
Average before squaring, using convexity. The same twelve-vector
fourth moment gives
\[
 2\|N_G\|_F^2\le (6-\|T\|_F^2)\operatorname{tr}(I-G^TG).
\]
In fact, the right product has fourth-moment numerator
\((6-\|T\|_F^2)\operatorname{tr}(I-G^TG)
 -2\operatorname{tr}((I-G^TG)T^TT)\).
The subtracted trace is nonnegative because its factors are PSD.
The left bound has the same trace and norm coefficients, and the
squared mean also contributes the nonnegative term
\((\operatorname{tr}N_G)^2\).
Thus, with \(L_{\rm tr}=d_0+.2595=281/1000\),
\[
 \|T\|_F^2\le \frac{6L_{\rm tr}}{2\mu+L_{\rm tr}}=\frac{1686}{1721}.
\]
Adding the unit upper bound on each deleted border gives the claimed
bound on \(\lambda_5\).

### Directed cuts and replay

In the super-19 branch \(x=\lambda_5-3>0\), so the obstruction
forces \(\lambda_4<7957/2000\). The ordered covariance then gives
\[
 \min(s-\Delta,2t-r)\ge x>\eta+3s^2+43/2000.
\]
The strict inequality holds throughout the super-19 reduction. In
particular it excludes the closed collision band
\(9/125\le s\le73/1000,\ 1/25\le2t-r\le21/500,\ \eta\ge1/200\),
where the lower bound exceeds the upper bound by at least \(13/250000\).

Use \(43/2000\) in the outer and loss-interval direct cuts and in
\(L_*=\max(\eta_*+4e_{\rm lo},\eta_*+3e_{\rm lo}+43/2000)\) for
the skew-loss cuts. The direct cuts compare a closed-interval maximum
against the strict lower bound, so equality excludes. The skew-loss
cuts use the weak outward floor \(x\ge L_*\). The same projection
quotient decreases in \(x,\eta,e\) on its stated domain. In each
certified skew-loss cell the two closed ratio bins meet at \(1/2\),
with \(\Delta=0\) included by the zero-ratio convention.

The excess threshold \(3/500\) is exactly 5,033,164,800 grid units
at \(N=50000\cdot2^{24}\). The outer root and the inner depth caps
are those of the geometric cover. Both traversals use closed
children with a common midpoint.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --collision --bits 24 --limit 80000
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --collision --reverse --bits 24 --limit 80000
~~~

Both runs close all 28,243 leaves after 28,242 splits, with maximum
outer depth 27. The SHA-256 of the compact JSON array of sorted
integer leaf coordinates and rule codes is
a4bcdc76b7397c1d02530630758078d47497616c7ae9894499edd915603ff937.
This excludes equality at \(9503/500\). Attainment and scaling give
\(19\le M<9503/500\) at cap one and \(19/25\le M<9503/12500\)
at cap \(1/25\). The previous \(47517/2500\) endpoint improves
by \(1/1250\) at cap one.

## Earlier exact covers

Set \(\eta_*=991/50000>1/64\), and take
\(N=50000\cdot2^{24}\) so the threshold and outer endpoints are
represented exactly. Cover \([0,1/4]\times[0,1/2]\times[0,1]\)
by closed bisection. For a box let \(e_*\) be \(s_{\rm lo}^2\)
rounded down to the grid and \(m_*=\eta_*+4e_*\).
Let \(H_*=\min(t_{\rm hi},2t_{\rm hi}-r_{\rm lo})\); this bounds
\(2t-r\) since \(r>t\). The linear cuts use
\(s\ge m\), \(r>t\), \(r+t\le1\), \(2t-r\ge m\) and \(t>m\).

For energy, bound the three terms of \(F\) separately, rounding the
positive root up and the subtracted root down. When
\(4r_{\rm hi}\le1-t_{\rm hi}\) and \(4t_{\rm hi}\le1-r_{\rm hi}\),
the corresponding terms in the partial derivatives yield
\(\partial_rF\ge0,\ \partial_tF\le0\), so use \(F(t_{\rm lo},r_{\rm hi})\)
by continuity. Compare the resulting upper bound strictly against
\(\eta_*+3e_*\).

The projection quotient decreases in \(\eta,e\) for \(H\le1/2\)
since the derivative numerators are \(H-1+e\) and \(5H-4-\eta\).
It increases in \(H\). Lowering \(\eta,e\) keeps the positive
denominator positive. Therefore with \(g_*=1-\eta_*-5e_*\),
upper bounds for the projections are
\[
V_*=(s_{\rm hi}-m_*)/g_*,\qquad X_*=(H_*-m_*)/g_*.
\]
After the linear cuts both numerators are nonnegative. The replay
rounds their square roots up and clips them to one.

For sine coordinates \(a,b\in[0,1]\) the function
\[
\sin\min(\pi/2,\arcsin a+\arcsin b)=
\begin{cases}
1 & a^2+b^2\ge1,\\
a\sqrt{1-b^2}+b\sqrt{1-a^2} & a^2+b^2<1
\end{cases}
\]
is increasing in both arguments. Round each positive term up on
the grid to compute an upper bound. Compose the operation to obtain
\(P\), an upper bound on the sine of the clipped sum
\(\arcsin s+\arcsin\sqrt X+\arcsin\sqrt{V_0}\).
If \(t_{\rm lo}>P^2\) the old angular test excludes the box.

For the fourth-singular-value test, use the same operation with
\(\sqrt{t_{\rm hi}}\) rounded up in place of \(s_{\rm hi}\)
to obtain a fourth-singular-value upper bound. When \(P\le1/3\),
the angular sum is unclipped for any admissible point. By the
mean value theorem and the derivative bound on \([0,1/3]\),
\[
A_0\le\tfrac98(P-\sqrt{t_{\rm lo}}),
\]
where the lower square root is rounded down. Thus both guards and
the two distinct exclusion caps are tested with inclusive integer
comparisons. The strict separation in (4) excludes equality in
the caps.

The fifth test uses the same \(P\le1/3\) guard and requires
\(s_{\rm lo}>0\). It rounds the bounds on \(A_0,b_0,\Delta,Q,R,a_0\)
upward, using \(\sqrt{g(s-m)}=g\sqrt{V_0}\le\sqrt{V_0}\) in (3).
It makes up to three tightening passes on \(b_0,\Delta\) while the
upper bound on \(\Delta\) is strictly below \(s_{\rm lo}\).
For \(s-e-\sqrt Q\), use \(s_{\rm lo}\) in \(s-s^2\), which increases on
the root interval, and round the squared term and \(\sqrt Q\) upward.
Divide for the \(a_0\) bound only when this lower bound is positive.
Use the sharper corner estimate only when the upper bound on \(R\)
is at most \(15/64\). The test excludes a box when \(t_{\rm lo}\)
strictly exceeds the square of the rounded-up sine in (5). Both
children contain the midpoint and every leaf must pass an exclusion test.

~~~sh
python3 -I -B experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py
~~~

The retained five-cut replay gives 802 linear, 78289 energy, 41494
angular, 22389 fourth-singular-value and 30451 completion concentration
exclusions after 173424 splits, for 173425 leaves.
Reaching the split limit or the grid resolution raises an error.
Together with the matrix reduction and attainment, this finite
integer computation excludes the upper endpoint and gives the strict bound.

## The collision lift at 19.005

Work in the common collision frame of the preceding cover. Let \(u\)
be a unit collision coefficient and let \(v\perp u\) be the unit
coefficient with the rank-two skew witness. Put \(P=A(u)\) and
\(A(v)=H+K\), where \(H\) is symmetric and \(K\) is skew. On the
leading five-dimensional coefficient space the Frobenius Gram \(S\)
has eigenvalues \(\lambda_1,\ldots,\lambda_5\). Since
\(\|K\|_{\rm F}^2\le2\), completing \(u,v\) to an orthonormal basis
gives
\[
\|H\|_{\rm F}^2\ge 5+h-\|P\|_{\rm F}^2,\qquad
h=p_5-19+3s^2,\quad s^2=4-\lambda_1 .
\]

The ordered singular diagonal of \(P\) is
\((p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t)\). Put \(J=\{1,2\}\),
\(i=3\), \(B=\{4,5\}\), \(d=1-t\), \(d_j=1-p_j^2\), and
\(D=d_1+d_2\). With \(k=2t-r\) we have
\(\|P\|_{\rm F}^2=3+k-D\). The preceding cutoff
\(\lambda_5-3>h+43/2000\) gives \(0\le D<Q=k-h-43/2000\).
Write \(F=\sqrt{dr}-\sqrt{t(1-r)}-(r-t)\) and
\(\epsilon=F-h\ge0\).

Use the preceding completion with a contraction \(L\) and weights
\(a_{jk}=\sqrt{(1-p_j)(1+p_k)}\), so that
\(2H_{jk}=a_{jk}L_{jk}+a_{kj}L_{kj}\).
On a transpose-invariant set of entries the sum of \(H_{jk}^2\)
equals the sum of \(w_{jk}L_{jk}^2\) minus the sum of
\(\sqrt{d_jd_k}(L_{jk}-L_{kj})^2/4\), where
\(w_{jk}=(a_{jk}^2+\sqrt{d_jd_k})/2\).
Equivalently \(w_{jk}=\rho_j+\gamma_k+g_{jk}/2\), where
\[
\rho_j=(d_j+1-p_j)/2,\quad \gamma_j=(d_j+p_j-1)/2,\quad
g_{jk}=(\sqrt{d_jd_k}-p_jp_k)(1-\sqrt{d_jd_k}-p_jp_k).
\]
The nonnegative \(\rho,\gamma\) contributions sum to at most
\(\sum_jd_j\) by the row and column contractions. If \(Q\le t\),
the only positive \(g_{jk}\) lie on the two orientations between
\(i\) and \(B\), with value \(F\). For the entries between \(J\) and
\(B\), the bound \(g_{jk}\le-M_0\) follows from \(d_j\le Q\), where
\[
M_0=(\sqrt{(1-Q)t}-\sqrt{Qd})(1-\sqrt t-\sqrt{Qd}).
\]
Use this bound when both factors are positive. For \(a=L_{B,i}\),
\(b=L_{i,B}^{\mathsf T}\), \(\alpha=1-\|a\|^2\),
\(\beta=1-\|b\|^2\), and
\(V=\|L_{B,J}\|_{\rm F}^2+\|L_{J,B}\|_{\rm F}^2\), the lower bound on
\(\|H\|_{\rm F}^2\) then gives
\[
\tfrac F2(\alpha+\beta)+\tfrac{M_0}2 V
       +\tfrac{\sqrt{dr}}2\|a-b\|^2\le\epsilon.
\tag{6}
\]

The weights meeting row or column \(i\) are at most their respective
weights on \(i\times B\) or \(B\times i\). To see this, hold \(p_i\)
fixed and differentiate in \(p_j\). The function \(w_{ij}\) decreases
for \(p_j^2\ge(1-p_i)/2\) and \(w_{ji}\) decreases for \(p_j\ge0\).
Here \(p_j^2\ge t>r/2\ge(1-p_i)/2\). These two sets therefore
contribute at most \(r+d+F\), using one row and one column cap. The
\(J\times J\) block contributes at most \(D\). Between \(J\) and \(B\)
all weights are at most \(W=1-\sqrt t+\sqrt{Qd}/2\).
Thus (6) gives
\[
 \|H_{B,B}\|_{\rm F}^2\ge N=d-\epsilon-2W\epsilon/M_0.
\]

For \(T=L_{B,B}\) the two contractions give
\(TT^{\mathsf T}+aa^{\mathsf T}\preceq I\) and
\(T^{\mathsf T}T+bb^{\mathsf T}\preceq I\). Also
\(H_{B,B}=\sqrt d\,(T+T^{\mathsf T})/2\).
In particular, \(\|T^{\mathsf T}a\|^2\le\alpha\) and
\(\|Tb\|^2\le\beta\). When \(2\epsilon<F\), (6) gives
\(\|a\|^2\ge1-2\epsilon/F>0\). Applying weighted Cauchy–Schwarz
to \(\|H_{B,B}a\|\le\sqrt d\,(\sqrt{2(\alpha+\beta)}+\|a-b\|)/2\)
bounds the square of the smaller absolute eigenvalue by
\[
 U=\frac{d\epsilon(4/F+2/\sqrt{dr})}{4(1-2\epsilon/F)} .
\]

The positive minor of \(S-\lambda_5I\) on the pair \(u,v\) gives
\(|\langle P,A(v)\rangle_{\rm F}|\le\sqrt{Q-D}\) since the second
diagonal is at most \(\lambda_1-\lambda_5<1\). The absolute sum of
the first two diagonal contributions is at most \(\sqrt{2D}\).
The middle diagonal contributes at most \(\sqrt{2r\epsilon/F}\)
by \(L_{ii}^2\le\beta\) and (6). Hence
\[
 |\operatorname{tr}H_{B,B}|
 \le Z=\frac{\sqrt{3Q}+\sqrt{2r\epsilon/F}}{\sqrt t},\qquad
 N\le U+(Z+\sqrt U)^2 .
\tag{7}
\]
The last inequality uses the two real eigenvalues of \(H_{B,B}\).
It is necessary under the checked positivity and ordering guards.

The exact replay uses \(\widehat Q=\min(t_h,2t_h-r_l)-h_l-43/2000\)
and \(\widehat\epsilon=F_h-h_l\) with directed grid rounding. It
excludes a box by (7) when a lower bound for \(N\) strictly exceeds
an upper bound for its right side. Both directions close 45,033
boxes at \(p_5=3801/200\). The same test leaves 407 boxes at
\(p_5=4751/250\) at the recorded depth. The octonion witness gives
the lower endpoint 19.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --lift --bits 24 --limit 80000
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --lift --reverse --bits 24 --limit 80000
~~~

## A joint corner bound at 19.004

The preceding energy test requires
\[
 F(t,r)=\sqrt{(1-t)r}-\sqrt{t(1-r)}-(r-t)\ge h
\]
on a possible collision. Bounding the two radicals and the affine
term independently can overestimate this energy. On a closed cell
with \(0<t_l\le t_h<r_l\le r_h<1\), check
\[
 16(1-t_h)\ge49r_h,\qquad
 16t_l\ge1-r_l,\qquad 1-r_h\ge4t_h .
\]
The partial derivatives satisfy
\[
 2F_r=\sqrt{(1-t)/r}+\sqrt{t/(1-r)}-2,\qquad
 2F_t=2-\sqrt{r/(1-t)}-\sqrt{(1-r)/t}.
\]
The first two guards give roots at least \(7/4\) and \(1/4\) in
\(2F_r\). The last gives a root at least 2 in \(2F_t\).
Thus \(F(t,r)\le F(t_l,r_h)\) throughout the cell. One upper and
one lower rounded square root enclose this single corner. The
driver takes the minimum of that bound and the preceding bound.

With this inequality the closed threshold \(p_5=4751/250\) is
excluded. The lower witness still gives 19. The original residual
test at this threshold identified 407 boxes. The three derivative
guards hold on each of them, and exact evaluation gives
\(F(t_l,r_h)-3s_l^2<333/100000\) in every box. The same corner
argument is now applied during the traversal.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --lift --excess-units 200 --bits 24 --limit 150000
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py --lift --excess-units 200 --reverse --bits 24 --limit 150000
~~~


## Residual cover at 19.0035

Use the same real PSD Gram and unit product-cap hypotheses. The test
uses the inclusive excess \(\eta\ge7/2000\), the common collision frame
\(P=A(u)=\mathrm{diag}(p_1,p_2,\sqrt{1-r},\sqrt t,\sqrt t)\), and a
transverse unit slice \(W=A(v)=H+K\) with \(\mathrm{rank}(K)\le2\).
Here \(H\) is symmetric, \(K\) is skew, and \(u,v\) are orthonormal.
Put \(h=\eta+3s^2\), \(s^2=4-\lambda_1\), \(d=1-t\), \(k=2t-r\),
\(Q=k-h-43/2000\) and \(\epsilon=F-h\ge0\). In the physical region,
\(0<t<r\le1-t\).

### Trace lift and the R105 split

In the notation of the trace lift above, write \(i=3\), \(B=\{4,5\}\),
\(a=L_{Bi}\), \(b=L_{iB}^T\), \(\alpha=1-\|a\|^2\) and
\(\beta=1-\|b\|^2\). The weighted energy bound gives
\(F(\alpha+\beta)/2\le\epsilon\). The row and column norm caps give
\(L_{ii}^2\le\min(\alpha,\beta)\le\epsilon/F\), hence
\[
 |\operatorname{tr}H_{BB}|\le
 \frac{\sqrt{3Q}+\sqrt{r\epsilon/F}}{\sqrt t}.
\]
This tightens the center term in the 19.0035 lift. At the
registered 19.004 threshold, the original center term in (7) gives
the two 70,503-leaf replays.

The depth-30 traversal at this excess gives 9,895 residual boxes.
The R105 box with endpoints
\((43827200000,44236800000,140902400000,141312000000,175718400000,176128000000)\)
on the grid \(G=838860800000\) splits at \(s=44032000000/G\).
The lower child closes by the inherited loss cover (reason 131).
The upper child closes by the energy corner (reason 1). Its outward
gap is \(977393938655743/12800000000000000000>7/100000\), and squaring
the two positive sides confirms the strict energy comparison.

### R106 skew-plane and covariance cut

Write \(J=\{1,2\}\), \(C_0=\{3,4,5\}\), \(T=L_{BB}\), and put
\[
 \begin{aligned}
 M&=(\sqrt{(1-Q)t}-\sqrt{Qd})(1-\sqrt t-\sqrt{Qd}),\\
 W_b&=1-\sqrt t+\sqrt{Qd}/2,\qquad
 V=\|L_{BJ}\|_F^2+\|L_{JB}\|_F^2,\\
 e_V&=MV/2,\qquad e_m=\epsilon-e_V,\qquad m=e_m/F .
 \end{aligned}
\]
Require \(0<Q\le t\), positive factors of \(M\), and \(m<1\).
The inherited weighted norm estimates give
\[
 \frac{F(\alpha+\beta)}2+e_V+\frac{\sqrt{dr}}2\|a-b\|^2\le\epsilon,
 \qquad \|H_{BB}\|_F^2\ge N=d-\epsilon-2W_b e_V/M .
\]
Set \(w=(a+b)/2\), \(n=w/\|w\|\), and choose a perpendicular unit
vector \(n'\) in \(B\). Since \(F<\sqrt{dr}\), the weighted budget gives
\(\|w\|^2\ge1-m\) and \(L_{ii}^2\le m\). The row and column contraction
bounds on \(T\) give
\[
 \|H_{BB}n\|^2
 \le d\big(1-((a^Tn)^2+(b^Tn)^2)/2\big)\le dm .
\]
This uses \(H_{BB}=\sqrt d(T+T^T)/2\) and convexity of the squared
norm. Thus \(z=(n')^TH_{BB}n'\) satisfies \(|z|\ge Z_0=\sqrt{N-2dm}\)
when \(N-2dm>0\).

The completion gives \(H_{Bi}=cw+e(a-b)/2\) with
\(c^2=(r+d+F)/2\) and \(e^2=c^2-\sqrt{dr}\). In coordinates
\((i,n,n')\), keep the two symmetric star entries \(c\|w\|\) and the
diagonal \(z\). The discarded center, bottom and star terms have
total squared Frobenius norm at most \((r+2d)m+e^2e_m/\sqrt{dr}\).
The least singular value of \(H_{C_0C_0}\) is therefore bounded below by
\[
 \gamma=\min(c\sqrt{1-m},Z_0)-\sqrt{(r+2d)m+e^2e_m/\sqrt{dr}} .
\]
The two weighted off-diagonal blocks give
\[
 \|H_{C_0J}\|_{\rm op}\le b_0=\sqrt{W_b e_V/M+W_c m},\qquad
 W_c=\frac{\max(2(1-\sqrt{1-r}),2(1-\sqrt{1-Q}))+\sqrt{rQ}}2 .
\]
In fact \(2\|H_{BJ}\|_F^2\le W_bV\) by the weighted norm identity,
and \(2\|H_{iJ}\|_F^2\le W_c(\alpha+\beta)\) by the same identity
and the row and column budgets at \(i\). The weights at \(i,J\) use
\(1-p_j^2\le D=2-p_1^2-p_2^2<Q\) on \(J\).

Put \(q=\|P\|_F^2=3+k-D\). The other three coefficient energies are
each at most \(\lambda_1\), giving \(q+\|W\|_F^2\ge7+h\). The weighted
completion bound \(\|H\|_F^2\le5-q+F\) gives
\(\|K\|_F^2\ge2-\epsilon\). For \(\epsilon<2\), the skew plane has an
orthonormal basis \(U\) with \(-K^2=(\|K\|_F^2/2)UU^T\). Averaging the
two contractive products of \(W\) yields \(H^2-K^2\preceq I\), so
\(\|HU\|_{\rm op}\le\sigma=\sqrt{\epsilon/2}\). When
\(\gamma>b_0+\sigma\), the \(C_0\) rows give
\(\|U_{C_0}\|_{\rm op}\le\rho=(b_0+\sigma)/\gamma<1\), and
\(U_J^TU_J=I-U_{C_0}^TU_{C_0}\) gives an inverse bound on \(U_J\).
The \(J\) rows then give
\(\|H_{JJ}\|_{\rm op}\le(b_0\rho+\sigma)/\sqrt{1-\rho^2}\).
Bound \(|\sum_{j\in J}p_jH_{jj}|\) by \(J_{\rm bound}\), the minimum
of twice this bound (when available) and the always valid
\(\sqrt{2Q}\) from Cauchy–Schwarz on the completion diagonal.

For the covariance \(S\), let \(l=3+h+43/2000\), \(u_*=4-s^2\) and
\(q_v=v^TSv\). The two PSD minors of \(S-lI\) and \(u_*I-S\) imply
\[
 |\langle P,W\rangle_F|^2
 \le \min((q-l)(q_v-l),(u_*-q)(u_*-q_v))
 \le (q-l)(u_*-q).
\]
The last inequality splits at \(q_v=l+u_*-q\). If
\(1-k-s^2\ge Q\), the product \((Q-D)(1-k-s^2+D)\) is at most
\(Q(1-k-s^2)\).

The two quadratic forms of \(L\) on \((e_i\pm n)/\sqrt2\) give
\(|L_{ii}+n^TTn|\le2(1-\|w\|)\). The repeated singular value
\(\sqrt t\) makes
\[
 \langle P,W\rangle_F
 =\sum_{j\in J}p_jH_{jj}
 +(\sqrt{r(1-r)}-\sqrt{td})L_{ii}
 +\sqrt{td}(L_{ii}+n^TTn)+\sqrt t\,z .
\]
The radical difference is nonnegative by \((r-t)(1-r-t)\ge0\).
All stated guards give the necessary inequality
\[
 \sqrt t\,Z_0 \le \sqrt{Q(1-k-s^2)}+J_{\rm bound}
    +(\sqrt{r(1-r)}-\sqrt{td})\sqrt m+2\sqrt{td}(1-\sqrt{1-m}).
\]

### Exact replay

The three derivative guards give both closed energy corners.
Integer square roots on the \(10^{-18}\) rational grid bound each
radical outward. For every closed bin \([j/b,(j+1)/b]\) of
\(e_V/\epsilon\), the code uses \(e_V\le(j+1)\epsilon_h/b\) and
\(e_m\le(1-j/b)\epsilon_h\) with a whole-box upper bound \(\epsilon_h\).
These bounds also hold at zero excess energy. The code certifies a
box only if every bin in a trial partition has a strictly positive
lower bound on the left side minus the right side.

~~~sh
driver=experiments/quantum-geometry/replay/flat-product-five-by-five-rational-cover.py
check=experiments/quantum-geometry/replay/flat-product-five-by-five-residual-cover.py
out=$(mktemp -d)
rc=0
python3 -IBS "$driver" --lift --excess-units 175 --bits 24 --outer-depth 30 --limit 150000 --remaining "$out/forward.json" || rc=$?
test "$rc" = 1 || exit 1
rc=0
python3 -IBS "$driver" --lift --excess-units 175 --bits 24 --outer-depth 30 --limit 150000 --remaining "$out/reverse.json" --reverse || rc=$?
test "$rc" = 1 || exit 1
cmp "$out/forward.json" "$out/reverse.json" || exit 1
python3 -IBS "$check" "$out/forward.json" "$out/forward" || exit 1
python3 -IBS "$check" "$out/reverse.json" "$out/reverse" --reverse || exit 1
diff -qr "$out/forward" "$out/reverse"
~~~

The root traversal exits 1 because its residual is nonempty. The
residual checker replays the named split and verifies the exact
partition of the 9,894 R105 residual boxes. R106 closes 7,396 whole
boxes with minimum gap greater than \(10^{-9}\). The remaining
2,498 boxes occupy \(1249/536870912\) of the root volume. At this
stage 123,076 of the 125,574 terminal leaves have been excluded.

### R107 common-frame projector and energy cuts

In the same physical frame, \(D=2-p_1^2-p_2^2\) and \(q=\|P\|_F^2=3+k-D\).
The inherited fifth-eigenvalue floor gives \(0\le D<Q\).
Retain three simultaneous costs
\[
 v_b=MV/2,\qquad
 m_b=F(\alpha+\beta)/2+\sqrt{dr}\|a-b\|^2/2,\qquad
 \ell_b=2-\|K\|_F^2 .
\]
The weighted norm estimate above gives
\(\|H\|_F^2\le5-q+F-v_b-m_b\).
The three orthogonal coefficient directions outside \(u,v\) each
contribute at most \(4-s^2\), so \(q+\|W\|_F^2\ge7+h\).
Also, \(\|K\|_{\rm op}\le1\) by the contraction of \(W\) and \(W^T\).
The symmetric and skew parts are Frobenius orthogonal. Together with
the rank bound this yields
\[
 v_b+m_b+\ell_b\le \epsilon,\qquad v_b,m_b,\ell_b\ge0 .
\tag{8}
\]
The preceding estimates for \(n,Z_0,\gamma,b_0\) apply with \(e_V=v_b\)
and \(m=m_b/F\). In detail,
\[
 \begin{aligned}
 Z_0^2&=d-\epsilon-2W_b v_b/M-2dm,\\
 \gamma&=\min(c\sqrt{1-m},Z_0)-\sqrt{(r+2d)m+e^2m_b/\sqrt{dr}},\\
 b_0^2&=W_bv_b/M+W_cm .
 \end{aligned}
\]
Here \(Z_0\) is a lower bound on \(|z|\) when \(Z_0^2>0\).
The bound on the star mismatch follows from the actual cost \(m_b\).

Since \(\epsilon<2\), \(K\) has rank two. Let \(U\) have orthonormal
columns spanning its support and put \(R=UU^T\).
Then \(-K^2=\kappa^2R\) with \(2(1-\kappa^2)=\ell_b\).
The averaged contraction \(H^2+\kappa^2R\preceq I\) gives
\(\|HU\|_{\rm op}\le\sqrt{\ell_b/2}\). On rows \(C_0\) this implies
\(\|U_{C_0}\|_{\rm op}\le\rho\), with
\[
 \rho=\min(1,(b_0+\sqrt{\ell_b/2})/\gamma)
\]
when \(\gamma>0\), and \(\rho=1\) otherwise. The projector therefore
satisfies \(\sum_{j\in J}(1-R_{jj})=\|U_{C_0}\|_F^2\le2\rho^2\).

For \(j\in J\), average the squared norms of
\((xP+yW)e_j\) and \((xP+yW)^Te_j\).
Both are bounded by \(x^2+y^2\) for all real \(x,y\).
The resulting positive semidefinite \(2\times2\) matrix has diagonal
\(1-p_j^2,\ \zeta_j=1-\|He_j\|^2-\kappa^2R_{jj}\) and
off-diagonal \(-p_jH_{jj}\). Its determinant is nonnegative also at
\(p_j=1\). Use \(\zeta_j\le (1-\kappa^2)+(1-R_{jj})\) and
Cauchy–Schwarz to get
\[
 \left|\sum_{j\in J}p_jH_{jj}\right|
 \le \sqrt{D(\ell_b+2\rho^2)} .
\]
Combine this with the preceding covariance minor
\(|\langle P,W\rangle_F|\le\sqrt{(Q-D)(1-k-s^2+D)}\).
Cauchy–Schwarz on the two terms uses the same \(D\), and
\(k-D\ge k-Q=h+43/2000\). The center cancellation above now gives
the necessary inequality
\[
 \sqrt t\,Z_0\le
 \sqrt{Q(1-h-43/2000-s^2+\ell_b+2\rho^2)}
 +(\sqrt{r(1-r)}-\sqrt{td})\sqrt m
 +2\sqrt{td}(1-\sqrt{1-m}).
\tag{9}
\]

For the closed box, verify
\(\sqrt{(1-t_h)/r_h}+\sqrt{t_l/(1-r_l)}\ge2\) and
\(\sqrt{r_l/(1-t_l)}+\sqrt{(1-r_h)/t_h}\ge2\) with outward
rational bounds. These are sufficient for both derivative signs,
giving \(F(t_h,r_l)\le F(t,r)\le F(t_l,r_h)\).
The 517 energy-corner boxes have \(F_h<h_l\) at \(\eta=7/2000\).
With \(a=h_l+r_h-t_l>0\), this is also tested exactly by
\(r_h-t_l-a^2<2a\sqrt{t_l(1-r_h)}\), using the sign of the left
side and a squared comparison. Those boxes also carry a projector
certificate at the local excess \(7/2000-(h_l-F_h)-1/100000\).

For (9), scale the triangular simplex of three costs by the
whole-box upper bound \(\epsilon_h=F_h-h_l\). Every feasible
triple is dominated coordinatewise by a point on this simplex.
This includes \(\epsilon_h=0\). A simplex leaf uses the maximum of
each coordinate at its vertices. The code bounds the left side
downward and the right side upward, with positive denominators and
square roots checked using rational endpoints. A cell closes when
every simplex leaf has a strictly positive gap. The verifier
reconstructs the closed midpoint triangles from their addresses,
checks prefix-freeness and total weight \(\sum 4^{-\mathrm{depth}}=1\),
and independently recomputes each recorded gap from the address.

The complete replay uses the registered exclusion and traversal.
It checks the original 125,573-leaf endpoint-and-reason digest and
replaces the named R105 parent with its two exact children. It then
assigns the R106 and R107 reasons to the original residual endpoints.
A walk of the same binary bisection tree checks every terminal box
and depth, including the depth-31 children. The resulting root
partition has exact volume \(G^3/8\), 125,574 excluded leaves and no
remainder. The R107 step closes 1,981 projector boxes and 517 energy
boxes with 6,215 simplex leaves.

~~~sh
set -eu
replay=experiments/quantum-geometry/replay/flat-product-five-by-five-projector-cover.py
out=$(mktemp -d)
python3 -IBS "$replay" "$out/forward"
python3 -IBS "$replay" "$out/reverse" --reverse
diff -qr "$out/forward" "$out/reverse"
~~~

The complete replay exits 0. The underlying 19.0035 traversal still
returns 1 at its recorded depth. The inherited octonion witness
attains 19. The unit product cap bounds the trace of a feasible PSD
Gram by 25 using the standard product basis, so the closed feasible
set is compact in the finite-dimensional matrix space. Continuity
of \(p_5\) and exclusion at the inclusive threshold give an attained
maximum in \([19,38007/2000)\).

## Regression anchors and numerical scope

The #2722 replay checks the signed-octonion spectrum and PSD
completion identity. The #2753 three-cut certificate established
\(M<951029/50000\).
The replay retains the #2770 four-cut cover at \(\eta_*=41/2000\)
with 804 linear, 280596 energy, 22135 angular and 376080 minor
exclusions after 679614 splits.
The previous scalar relaxation has an exact survivor at
\((\eta,s,t,r)=(41/2000,11/250,169/2000,1261/10000)\).
The replay checks its positive energy and angular slacks with
directed roots, then excludes the same row using (1)--(4).
The equal-spectrum plane fixture retains the same Frobenius
coupling and shows a bad-plane minor of \(-5/16\), illustrating
the importance of the relative frame. The fixtures concern only the scalar relaxation and the two-plane
constraint.

Earlier four-cut runs at \(19.02048\) and with only the first minor
guard at \(19.0205\) reached grid exhaustion. The five-cut run at
\(950990/50000\) also reached grid exhaustion. The third-slice
cover at 19.0159 reaches open grid cells at \(\eta_*=750/50000\)
and at zero. The refined cover reaches open grid cells at
\(\eta_*=700/50000\) and at zero. An open cell records an unresolved
necessary condition. Full-class sharpness at 19 remains open.

## Independent whole-root continuation at 19.00345

At the inclusive threshold \(380069/20000=19.00345\), apply the
same real symmetric PSD unit-product-cap model and the inherited reduction
and common physical SVD-frame hypotheses above. Let \(\eta_*=69/20000\),
\(h\ge\eta_*+3s^2\), and \(0\le D<Q=k-h-43/2000\), where
\(k=2t-r\le t\). For a closed outer cell, the floor exclusion uses
\[ Q\le \min(t_h,2t_h-r_l)-\eta_*-3s_l^2-43/2000. \]
A nonpositive upper bound contradicts the strict floor, including equality.
The energy corner uses the strict outward energy test and the independent
squared comparison, and every projector simplex leaf requires a strictly
positive rational margin in (9). Radical directions, positive denominators,
monotonicity guards and closed midpoint simplex coverage use the preceding
projector enclosure. The exact equality floor and energy boundary cases are
also exercised by the continuation entry point.

The new root search starts with all 1,024 depth-ten subtrees. It runs the
registered integer exclusions with inner depth eight, using the projector
condition from outer depth 23, with simplex depth three until depth 29 and
six thereafter. The `tight_center` option of the canonical 19.0035 driver
is false at this exact excess. The resulting endpoint-and-reason partition
is independent of task completion order because it is sorted before hashing.
Every successful loss and overlap cover is audited as a closed interval
partition. At depth 30 the root has 62,154 leaves, of which 62,056 are
excluded and 98 remain. The root's sorted tuple SHA-256 is
`5eb8d9666303f65b87284cb2fd8d7c58c043827bf7d199a46dfee8af11a19954`.
Of the 27,324 new root exclusions, 9 use the strict floor, 19,992 use
energy, and 7,323 use the projector condition.

Refine the 98 residuals by the same longest weighted side rule with at
most six added outer splits along a branch and simplex depth eight. This
uses 269 splits, with 352 excluded descendants and 15 unresolved. Refine
those 15 with outer depth nine and simplex depth ten, yielding 85 excluded
and nine unresolved descendants after 79 splits. The final nine pass
registered reason 131, with full closed loss and overlap interval checks
in both directions. Every certificate is verified from its exact endpoints
and integer barycentric simplex addresses. The composition consumes the
exact open endpoint set at each refinement, checks integer volume, and
walks the complete binary tree to check coverage of the original root.

| Stage | Excluded leaves | Remaining leaves | Added splits |
|---|---:|---:|---:|
| Root | 62056 | 98 | 62153 |
| First refinement | 352 | 15 | 269 |
| Second refinement | 85 | 9 | 79 |
| Final replay | 9 | 0 | 0 |
| Complete | 62502 | 0 | 62501 |

Altogether there are 46,886 verified projector simplex leaves and 27,761
floor, energy and projector exclusions. The exact integer volume is
\(838860800000^3/8\), the complete sorted tuple SHA-256 is
`92a9ec3c0313860c434d835494e4bbae2fec1ba0c0ea68080599c8de11d67d03`,
and the global report SHA-256 is
`9687aae75c2ec003ec34babe2ffd79ec721b74354fb6cd9b900f3e45cf352c43`.
The compactness and attainment argument above now yields
\(19\le\max p_5<380069/20000\), improving the upper bound by \(1/20000\).
The argument uses the inherited classical geometric reductions and exact
integer and rational certificate checks. The original Lean scalar lemmas
and R109 common-plane matrix lemma have their separate scoped receipts.

The continuation is replayable offline against the pinned canonical
19.0035 source files using Python 3 with assertions enabled.

~~~sh
out=$(mktemp -d)
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-345-cover.py "$out/closure" --workers 1
~~~

The full entry point exits zero after all stages and deterministic receipt
checks. The three intermediate searches each exit one for their nonempty
residuals, and their certificate verifiers, final nine-cell replay and
composition each exit zero. The `root-partition.json` file retains every
outer endpoint and reason for the final composition.

At the optional inclusive threshold \(76013/4000=19.00325\), the exact
R106 source consists of 2,498 cells from the 19.0035 cover. Here 517
energy and 816 projector exclusions leave 1,165 cells of relative root
volume \(1165/1073741824\). A further local refinement closes 6,949
descendants and leaves 5,405 with relative volume \(5405/34359738368\).
Both local partitions and their strict certificate margins replay exactly.
These computations cover only the local 19.00325 frontier. The next
section independently starts from the full root and closes the threshold.

## Physical support at the inclusive threshold 76013/4000 (19.00325)

### Scope and inputs

Let the original Gram be real symmetric and positive semidefinite on
`R^5 tensor R^5`, of arbitrary rank, with a unit quadratic cap on every
real product vector. The objective is its five largest raw eigenvalues,
counting multiplicity and zeros. Use the original super-19 reduction,
the exclusion of lambda_1 >= 4, the real contractive leading-five pencil,
its common collision SVD frame with the rank-at-most-two transverse skew
witness, the #2722 contraction completion, and the R101 inclusive fourth-value
cutoff giving the strict fifth-eigenvalue floor q > 3+h+43/2000. The covariance is that of the same pencil in the same coefficient
frame. The cap-region calculation below uses these premises and the
original R107 energy and derivative bounds. The rank-two compression is
applied only where F-h < 2, which excludes vanishing skew from that branch.

The definitions are those of the R107 proof. In particular,
`P=diag(p_1,p_2,sqrt(1-r),sqrt(t),sqrt(t))`, `W=H+K`, `J={1,2}`,
`E={3,4,5}`, `d=1-t`, `k=2t-r`,
`D=2-p_1^2-p_2^2`, `q=3+k-D`, `h=eta+3s^2`,
`c0=43/2000`, `Q=k-h-c0`, and `epsilon=F-h`.
The strict floor is `0 <= D < Q`. All products, matrix norms and
orthogonal projections below are real. The symbols `v,m_b,ell` are the
three R107 nonnegative costs, with `m=m_b/F` and
`v+m_b+ell <= epsilon`. In the PSD branch `m<1` and
`K^T K=kappa^2 Pi`, where Pi has rank two and
`kappa^2=1-ell/2`.

### Covariance and the physical minor

The R107 weighted completion gives
`||H||_F^2 <= 5-q+F-v-m_b`. The orthogonal decomposition of W yields
`z=||W||_F^2 <= 4-k+D+F-v-m_b-ell`.
Let `l=3+h+c0` and `u=4-s^2`. The lower covariance compression gives
`|<P,W>_F|^2 <= (Q-D)(z-l)`. With `D < Q` the second factor is at most
`1-2(h+c0)+F-v-m_b-ell`. For an independent bound, the two-sided
covariance compression gives
`|<P,W>_F|^2 <= (Q-D)(1-k-s^2+D)`, giving the alternative factor
`1-h-c0-s^2`. The code uses the minimum of the two upper factors, with
the nonnegative costs dropped in the first factor.

Write `C=H_EJ`, `c=||C||_F` and
`tau=tr(P_E Pi)=2-tr(P_J Pi)`, where P_E and P_J in this expression
are coordinate projections. The inherited averaged cap minors at the
two retained coordinates and Cauchy–Schwarz give
`|sum_{j in J} p_j H_jj|^2 <= D(ell+kappa^2 tau-||H_:J||_F^2)`.
This follows by summing the exact lower diagonals
`1-||H e_j||^2-kappa^2 Pi_jj` of the two PSD coefficient minors.
Dropping the retained-row energy and using `kappa^2 <= 1` gives
`D(ell+tau-c^2)`. Thus it suffices to upper-bound `tau-c^2`.
The sum of the covariance and retained-trace absolute values is at most
`sqrt(Q (cov+ell+bound(tau-c^2)))` by Cauchy–Schwarz with
the common factors `Q-D` and `D`.

### Two-sided support of the common skew plane

The two contraction defects are `S +/- T`, where
`S=I-H^2-K^T K` and `T=HK-KH`. Both are PSD. Applying PSD
Cauchy–Schwarz to each and then ordinary Cauchy–Schwarz to the two
resulting terms gives `|x^T T y|^2 <= (x^T S x)(y^T S y)`.
Take orthonormal basis matrices U for Pi and Uperp for its complement.
Set `A=U^T H U` and `B=Uperp^T H U`.
The off-diagonal block `Uperp^T T U` is B times kappa times
a two-dimensional orthogonal skew rotation. If
`Uperp^T S Uperp <= delta I`, take the supremum over complement
unit vectors and sum over the two plane coordinates to obtain
`kappa^2 ||B||_F^2 <= delta (ell-||A||_F^2-||B||_F^2)`.
Here the bracket is exactly the trace of the plane block of S.
In particular,
`||B||_F^2 <= ell delta/(delta+kappa^2)`.
Also `||A||_op <= sqrt(ell/2)` from the averaged plane defect.

If `sigma_min(H_EE) >= gamma0 > 0`, write `X=U_J,Y=U_E`.
The E rows of HU give `gamma0 sqrt(tau) <= c+sqrt(ell)`.
The E rows of `HU=UA+Uperp B` also give
`(gamma0-sqrt(ell/2)) sqrt(tau) <= c+sqrt(ell delta/(delta+kappa^2))`.
The first pass uses `delta=1`. The refinement can certify a smaller
delta. An upper bound tau0 on tau gives
`||x_J|| <= sqrt(tau0)` for every unit x in the orthogonal complement
because `||P_J Uperp||_F^2=tau`. For tau0 < 1 it follows that
`||H x|| >= gamma0 sqrt(1-tau0)-c sqrt(tau0)` by restricting Hx
to E. A nonnegative lower bound sigma (clipped at one) gives
`delta=1-sigma^2`. For tau0 >= 1 take sigma=0.
For each leakage estimate of the form `sqrt(tau) <= (c+a)/gamma`,
cap the positive lower bound gamma at one. Then
`(c+a)^2/gamma^2-c^2` is nondecreasing in both c and a on their
nonnegative domains. Substitution of their upper bounds is valid even
with the subtracted term. The alternative `tau-c^2 <= 2` always holds.

### Diagonal lower bound

For an edge the completion implies
`2 H_jk^2 <= (1-p_j p_k)(L_jk^2+L_kj^2)`. This gives independent
upper bounds on the squared J,B norm and on c without changing the
R107 geometric construction or gamma formula.

The second pass also retains the unused B weights in the principal
plus star bound. Use `a=L_Bi`, `b=L_iB^T`,
`alpha=1-||a||^2`, `beta=1-||b||^2`, `w=(a+b)/2`,
and `n=w/||w||`. The row and column budget keeps an extra
`rho_B alpha+gamma_B beta` below `D+r+d+F` in the upper bound on
the principal plus star energy. In fact the principal block has at
most `D+rho_i beta+gamma_i alpha`, and the two star caps add at most
`(rho_B+gamma_i)||a||^2+(rho_i+gamma_B)||b||^2+F`.
The mirrored two B rows and columns give
`||H_BB n||^2 <= d(1-||w||^2)`. At most twice this squared norm
is subtracted when passing from the B-block energy to the remaining
diagonal in the `(n,n')` frame. Write
`a0=(alpha+beta)/2` and
`b0=sqrt(dr)||a-b||^2/(2F)`. Then `a0+b0=m`, and
`1-||w||^2=a0+F b0/(2sqrt(dr))`.
Since `rho_B >= gamma_B >= 0`, the net subtraction is bounded by
`2rho_B a0+d F b0/sqrt(dr) <= (d+1-sqrt(t))m`.
This uses `F<sqrt(dr)` and `2rho_B=d+1-sqrt(t) >= d`.
Consequently the second pass can lower-bound the square of the
`n'` diagonal by
`d-epsilon-(1-sqrt((1-Q)t))V-(d+1-sqrt(t))m`,
taking the sharper available upper coefficient on V from the R107
weighted identity and the edge Cauchy bound. The first pass uses the
same estimate with `2dm` as the last subtraction. Both keep the
original center cancellation and the sparse three-by-three core
error estimate.

### Checking the closed cells

Each cut subtracts the covariance, retained-trace and signed
center bounds from the lower `sqrt(t) Z` of the remaining diagonal
contribution. A strictly positive directed rational gap excludes the
closed box. The original outward 10^(-18) radical grid encloses
both sides by squared rational inequalities. The original derivative
guards bound F on each box and the simplex addresses cover the entire
set of nonnegative costs with sum at most epsilon. The verifier
reconstructs integer barycentric maxima, requires prefix-free complete
closed simplex covers, and recomputes each positive margin. Outer cells
are verified by exact midpoint trees and rational volumes. The same
inclusive excess 13/4000 is used in all three local certificates.
The geometry above is a classical derivation. The original R109 Lean
graph trace lemma is separately attested and the numerical proof uses
the diagonal cap minors.

For a further bound on the same subtraction, keep the difference of
the two unused B weights. The identity
`alpha-beta = <b+a,b-a>` gives
`|alpha-beta| <= 2 sqrt(2 F b0/sqrt(dr))`.
Since `rho_B-gamma_B=1-sqrt(t)`, the debit is bounded by
`d m + (1-sqrt(t)) sqrt(2 F b0/sqrt(dr)) - d(1-F/sqrt(dr)) b0`.
Completing the square in `sqrt(b0)` gives the upper bound
`d m + (1-sqrt(t))^2 F / (2 d (sqrt(dr)-F))`.
The third pass tests the positive denominator with outward endpoints
and uses the minimum of this bound and the second-pass bound.

### Retaining the deficit in the covariance bound

For `x=|<P,W>_F|`, the final pass uses `x^2 <= (Q-D)(A+D)`, with
`A <= min(1-k+F-h-c0, 1-k-s^2)`. The first term comes from the
transverse energy and the second comes from the two-sided covariance
compression. Let Qhi and Ahi be upper bounds from the box and take an
outward rational upper bound M on `sqrt(Qhi Ahi)`. For `Ahi>Qhi`
and `M>0`, set `b=(Ahi-Qhi)/(2M)>0`. Expanding the product and
using `(x-M)^2 >= 0` gives
`x <= M-bD` because the quadratic remainder is `-D^2`.
With `E0 >= ell+tau-c^2`, completing the square gives
`sqrt(D E0)-bD <= E0/(4b)`. The total covariance and retained
trace is at most `M+E0/(4b)`, and the final pass takes the minimum
with the previous Cauchy–Schwarz upper bound. These are closed
inequalities, so the only strict comparison needed from the cell
checker is the positive exclusion margin.

### Whole-root consequence

The global check starts independently at the full parameter root
`[0,1/4] × [0,1/2] × [0,1]` with excess exactly `13/4000`.
The hash-pinned R108 canonical integer driver has the original R110
exclusion predicates at this excess. Its tighter center gate applies
only at the earlier 19.0035 threshold. The registered root traversal
audits every successful closed loss and overlap interval. The root
tree auditor checks the exact full binary partition and integer
volume. Every root terminal assigned to the new projector, floor,
or energy rule is independently replayed from its simplex addresses.
Those root terminals with no exclusion are joined to the four
successive exact frontier verifications by digest. The binary
refinement at each stage preserves the entire closed source union.
The final residual is empty. The local replay of the R108 cells is
a separate calculation and is unnecessary for the global implication.

The original product-capped PSD set is closed, and its trace is at
most 25 by the 25 standard product basis vectors. It is compact,
and the five-largest-eigenvalue sum is continuous. The complete
closed partition excludes the inclusive target, so the attained
maximum is strictly below `76013/4000`.

### Registered combined replay

With both continuations applied to the R108 canonical 19.0035 candidate,
use Python 3.11 or newer with assertions enabled.

~~~sh
python3 -IBS experiments/quantum-geometry/replay/flat-product-five-by-five-325-cover.py \
  "$saved_345_forward" "$saved_325_root_and_refinements"
~~~

This read-only command validates the registered 19.00345 result and
search/checker exits, pins the original 19.00325 root and frontier
receipts by SHA-256, and independently checks the five 19.00325
certificate files using the shared checker. The checker reconstructs
midpoint trees and prefix-free simplex covers and compares all five
verifier receipts byte for byte. The initial 19.00325 whole-root
partition is attested by its original root receipt and canonical
sorted tuple digest. Each refinement uses the exact residual from the
preceding stage.

| Stage at 19.00325 | Input cells | Added midpoint splits | Excluded leaves | Remaining | Search exit | Verifier exit |
|---|---:|---:|---:|---:|---:|---:|
| Full root | 1 | 70,595 | 69,260 | 1,336 | 1 | |
| Verify root support/floor/energy subset | 30,829 | 0 | 30,829 | 0 | | 0 |
| Completion | 1,336 | 916 | 957 | 1,295 | 1 | 0 |
| Imbalance | 1,295 | 1,177 | 2,321 | 151 | 1 | 0 |
| Deeper imbalance | 151 | 5,108 | 2,692 | 2,567 | 1 | 0 |
| Covariance tangent | 2,567 | 0 | 2,567 | 0 | 0 | 0 |

The support/floor/energy row rechecks a subset of the exclusions in
the first row. The composed cover has 77,797 excluded leaves, 77,796
splits, and 267,130 checked simplex triangles. The 19.00325 root's
sorted tuple SHA-256 is
`194220d97f1faae4a0736e994f25ef036fbe4df5014e6bbad2c2f8ce19f96963`.
The final empty residual SHA-256 is
`29c552063a260235f9ba5f2eb8d053974f23ba887ca004d8efed839f24ae0a9d`.
The earlier 19.00345 complete partition SHA-256 is
`92a9ec3c0313860c434d835494e4bbae2fec1ba0c0ea68080599c8de11d67d03`.
Both programs carry file-level SHA-256 pins for the registered reports.

Passing `--regenerate-325 --workers 1` with a fresh second path
reruns the 19.00325 traversal and four searches under the same digest
checks. This mode requires more than 8 MiB of output space. The first
path still points to the saved 19.00345 forward replay.

## Partial exclusion at the inclusive target 19003/1000 (R117)

The attained lower value is 19 and the global maximum is strictly below
`76013/4000 = 19.00325` by the complete cover above. The target
`19003/1000 = 19.003` remains open. This continuation extends the registered
R113–R116 partition by 1,189 closed boxes. The release base is the #3000
merge `61b9d525ed9c373c4d481e0ede3a0f90d0a1d3ea`.

### Model and premises

Let `G` be an arbitrary-rank real symmetric positive semidefinite Gram
matrix on `R^5 ⊗ R^5` with
`(a⊗b)^T G(a⊗b) ≤ ||a||² ||b||²` for every real `a,b`. The score
`p_5` sums the five largest raw eigenvalues with multiplicity and zero
padding. The continuation uses the inherited super-19 leading-five
orthonormal real contractive coefficient pencil, `lambda1 < 4`, the common
collision SVD frame, the transverse rank-at-most-two skew witness, the
#2722/R107 contraction completion, and the R101 strict fifth-eigenvalue
floor `lambda5 > 3+h+43/2000`. The orthonormal coefficient directions
`P` and `W` belong to the same pencil. The covariance, contraction and
skew-plane estimates use their common physical frame.

~~~text
P = diag(p1,p2,sqrt(1-r),sqrt(t),sqrt(t)), W = H+K, H^T = H, K^T = -K
J = {1,2}, i = 3, B = {4,5}, E = {i} ∪ B
s^2 = 4-lambda1, h = 3/1000+3s^2, d = 1-t, k = 2t-r
D = 2-p1^2-p2^2, Q = k-h-43/2000, 0 <= D < Q <= t
F = sqrt(dr)-sqrt(t(1-r))-(r-t), epsilon = F-h
v,m_b,ell >= 0, v+m_b+ell <= epsilon, m = m_b/F < 1
ell = 2-||K||_F^2 < 2, K^T K = (1-ell/2) UU^T, U^T U = I_2
~~~

The scalar checker requires `0<t<r<1-t` across each new box, the R110
derivative guards for the corner bounds on `F`, and positive denominators in
the applicable support estimates. The cost upper bound is
`epsilon_hi = F_hi-h_lo`.

### Retained trace and the common deficit

Write `T = sum_{j in J} p_j H_jj`, `c² = ||H_EJ||_F²`,
`tau = tr(P_E UU^T)`, and `kappa² = 1-ell/2`. The averaged
contraction minor gives
`(p_j H_jj)² ≤ (1-p_j²)(1-||H e_j||²-kappa² (UU^T)_jj)`.
Cauchy–Schwarz bounds `T²` by
`D(ell+kappa² tau-c²-||H_JJ||_F²)`.
Together with `T² ≤ (2-D)||H_JJ||_F²` this yields
`T² ≤ D(1-D/2)(ell+(1-ell/2)tau-c²)`.
On a cost triangle take `L ≥ ell`, `L < 2`, and `M ≥ tau-c²`
from the inverse and leakage bounds. Since `tau ≤ 2`, evaluating the trace
coefficient at `L` and dropping `-Lc²/2` gives the upper coefficient
`E0 = L+(1-L/2)M`.

The inherited floor-dependent covariance bound uses
`|<P,W>_F|² ≤ (Q-D)(A+D)` with
`A = min(1-k+F-h-43/2000-B_total, 1-k-s²)`, where
`B_total` lower-bounds the actual total cost. For each R116 supporting
line `R+b*x-bD` with `b>0`, put `y=1-D`. The common deficit satisfies
`sqrt(D(1-D/2)E0)-bD = sqrt(E0/2)*sqrt(1-y²)+b*y-b ≤ sqrt(b²+E0/2)-b`.
The checker takes the minimum of this joint upper bound, with the constant
`R+b*x` included, and the inherited upper bounds. It uses outward
square-root endpoints on the rational `10^-18` grid.

### Coverage and limits

The six closed total-cost bands have endpoint multipliers
`0, 1/2, 3/4, 7/8, 15/16, 31/32, 1` of `epsilon_hi`. In each
band any feasible cost triple is dominated coordinatewise by a point on
its upper-total face. The verifier reconstructs a complete closed midpoint
triangle cover of that face with integer barycentric coordinates, uses the
triangle coordinate maxima as upper costs, and uses the band lower endpoint
in the covariance bound. It checks 1,170,549 triangles in exact rational
arithmetic with minimum margin between `267/250000000000` and
`1069/1000000000000`, above the strict floor of `1/10^12`.

The box refinement uses midpoint splits cycling through `r,s,t` at depth
at most five. It starts with the 377 R116 residual boxes of the
`R115_untouched` family and closes 133 parents in full and 165 in part.
All endpoints are integers on grid `838860800000`, in the order
`(s_lo,s_hi,t_lo,t_hi,r_lo,r_hi)`. The normalizing root is
`[0,1/4] × [0,1/2] × [0,1]` of coordinate volume `1/8`.

| Closed box partition | Boxes | Fraction of root volume |
|---|---:|---:|
| New R117 exclusions | 1,189 | 14661/18014398509481984 |
| Cumulative full-cost exclusions | 157,618 | 18014398030187637/18014398509481984 |
| Remaining original-probe-1 family | 53,277 | 29253/1099511627776 |
| Remaining previously untouched R115 family | 796 | 13195/18014398509481984 |
| Total remaining cover | 54,073 | 479294347/18014398509481984 |

R117 removes `14661/27856` of its selected family by volume and
`14661/479309008` of the full R116 remainder. Volumes measure scalar box
geometry. The boxes have disjoint interiors. A shared face may belong to
both the closed exclusion union and the closed residual cover. The exact
unresolved scalar set is the closed residual cover with the closed
exclusion union removed, subject to the physical guards. Membership in
that set supplies only necessary conditions for a physical candidate.
The inherited original-probe-1 corner in the unit-grid microbox in
`expected.json` still gives a negative sufficient-test margin under R117
(approximately `-0.0034882784`). It supplies neither a feasible pencil
nor a lower bound.

The R114 row-0 restricted check uses `p1-p2 ≥ 1/25` and
`tau ≤ 1/25`, with `v+m_b ≤ 1/10000` sufficient for the leakage guard.
Its box is already covered by the full-cost union. The separate R115
signed fourth-moment exclusion on 1,283 parents requires
`v+m_b ≤ 1/10000`, `ell ≤ 1/1024`, and `p1-p2 ≥ 1/25`. It
contributes zero additional full-cost volume. The checked Lean
canonical-owner candidate concerns the local signed projector moment under
the full two-slice product cap. Admission, compiled registration and freeze
are pending. The classical spectral reduction, transfer to the physical
skew plane and numerical cover remain separate premises and evidence.

### Replay

The patch includes the original R117 certificate `coverage.json.gz`, its
exact expected report, and the Python replay. The replay reconstructs the
cumulative geometry through R116 from the original SHA-256-pinned inputs,
checks the R116 geometry report, and replays every new R117 cost triangle.
The older numerical inequalities enter through the prior verification,
including the completed R116 directed checker and exact Fraction spot
checks. The optional full-Fraction R116 run was discontinued. The 19.00325
global checker is the separate registered combined replay above.

Run from the repository root with Python 3.11 or newer and the original
external files at the locations recorded in `pins.json`.

~~~sh
python3 -Bs experiments/quantum-geometry/replay/flat-product-five-by-five-partial/replay.py --workers 16
~~~

For relocated evidence, `--geometry-pins PATH` takes a JSON object mapping
geometry input names from `pins.json` to replacement paths. The original
byte lengths and SHA-256 checks still apply. The R116 geometry file is an
optional cross-check because its exact rows are reconstructed from the
R116 certificate. The summary prints the exact volumes, minimum margin and
sorted-endpoint digests. Use `--boxes` to stream the verified closed
partition as JSON Lines. Every row contains its excluded or remaining
status, exclusion pass or residual family, and the six endpoints.
