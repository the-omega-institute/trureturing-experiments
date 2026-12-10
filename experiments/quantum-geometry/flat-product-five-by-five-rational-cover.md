# A rational interval certificate for the five-by-five leading sum

Let \(C\) be real symmetric PSD on \(\mathbb R^5\otimes\mathbb R^5\) with
\((x\otimes y)^TC(x\otimes y)\le\|x\|^2\|y\|^2\) for all real \(x,y\).
The sum \(p_5(C)\) of its five largest eigenvalues with multiplicity has
attained maximum \(19\le M<190133/10000\). The feasible set is closed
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
