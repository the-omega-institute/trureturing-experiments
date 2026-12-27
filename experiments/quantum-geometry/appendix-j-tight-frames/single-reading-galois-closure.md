# The Galois closure of a single reading

Supports Appendix J.3.2, proof of `prop-seven-slot-four-cycle-rational-table`, the paragraph on branch values and the Galois closure, and the corresponding sentences of the statement: at the generic point of each of the $24$ signed anchor curves, the squared reading $f$ of anchor $1$ or anchor $j$ against the first completing line is a function of degree eight on the ordered direction curve $W$; its Galois closure group, geometric and arithmetic, is $C_2^4\rtimes S_4$ of order $384$; the function field of the conic of first directions is the only proper intermediate field; and the Galois closure curve has genus $481$.

## 1. Setting

The notation is that of [two-address-fibres.md](two-address-fibres.md). For the missing edges $1j$ and its opposite, scale $r$ and sign $s$, the basis is (anchor $1$, anchor $j$, anchor $k/\sqrt r$) with Gram matrix $Q=\begin{pmatrix}1&x&a\\x&1&c\\a&c&1/r\end{pmatrix}$, the fourth anchor has coordinates $v=Q^{-1}(b,d,y/r)^{\mathsf T}$, the point $(x,y)$ lies on the anchor curve $\det Q/r-(b,d,y/r)\operatorname{adj}(Q)(b,d,y/r)^{\mathsf T}=0$, and
$$D=\tfrac73Q^{-1}-\operatorname{diag}(1,1,r)-r\,vv^{\mathsf T},\qquad H=D^{-1},\qquad U=Q-H.$$
The first completing line $\ell$ runs over the conic $U(\ell)=0$, and the other two lines are the $U$-null lines in the $H$-orthogonal plane of $\ell$, rational over the field of $\ell$ exactly when $\beta(\ell)=\ell^{\mathsf T}H\operatorname{adj}(U)H\ell$ is a square. So $W$ is the double cover of the conic branched at the four zeros of $\beta$. With $q_1$ the column of $Q$ belonging to the measured anchor, the squared reading is $f=(q_1^{\mathsf T}\ell)^2/(\ell^{\mathsf T}Q\ell)$: on the conic it is $\lambda^2/\nu$ with $\lambda$ quadratic and $\nu$ quartic, a map of degree four, and on $W$ it has degree eight.

## 2. Branch data

The program parametrizes the conic through a residue point $\ell_0$: with $b=(1,t,0)$, $\ell(t)=U(b,b)\,\ell_0-2U(\ell_0,b)\,b$. It then checks, at one residue anchor $(x,y)$ for each of the $48$ cases (three choices of $j$, four scales, two signs, two measured anchors), that:

- $\lambda$, $\nu$, $\beta$ have exact degrees $2,4,4$ in $t$ and no repeated root, and $\lambda,\nu$ are coprime; so $f$ has two double zeros and four simple poles, the point $t=\infty$ is not special, and $W\to$ conic is unramified over the zeros and poles of $f$ once the next item holds;
- $\kappa=2\lambda'\nu-\lambda\nu'$ has degree four; its four roots are the other critical points of $f$ (Riemann–Hurwitz for a map of degree four allows six ramification points, two of which are the double zeros);
- the polynomial $\prod_i(Y-f(t_i))$ over the roots $t_i$ of $\kappa$ (the characteristic polynomial of multiplication by $\lambda^2/\nu$ modulo $\kappa$) and the same polynomial over the roots of $\beta$ are defined (so $\nu$ is prime to $\kappa$ and to $\beta$), have no repeated root, have no common root and do not vanish at $Y=0$.

So, at that residue anchor, $f$ has exactly nine branch values on $W$, none of them infinite: $0$, with two simple ramification points on the conic, four critical values with one simple ramification point each, and four values at which exactly one point of the fibre on the conic is a branch point of $W$. Every condition is the nonvanishing of a polynomial in $(x,y)$ with $p$-integral coefficients on the anchor curve; since it holds at a point of the reduction modulo $p$ (where $Q$, $D$ and $U$ are invertible and the point is smooth), it holds at the generic point of the anchor curve. The program finds all $48$ certificates at $p=89$.

## 3. The group

The local monodromy of the degree-four map is a product of two transpositions over $0$ and a transposition over each of the four critical values; their product is one, so the four transpositions generate a transitive subgroup of $S_4$, which is $S_4$. Above, the monodromy of $W$ over each of the four new values is a transposition inside one fibre pair. The group $G$ embeds in the group $C_2\wr S_4=C_2^4\rtimes S_4$ preserving the four pairs and maps onto $S_4$; its intersection with $C_2^4$ is an $S_4$-submodule of $\mathbb F_2^4$ containing a vector of weight one, hence all of $\mathbb F_2^4$. So the geometric group is $C_2^4\rtimes S_4$. The pairing is defined over the base field (it is the conic of first directions), so the arithmetic group also lies in $C_2^4\rtimes S_4$, and it contains the geometric group; they are equal.

A block for $G$ on the eight sheets that meets two pairs contains, with a point $a$, its partner: the swap of the pair of $a$ alone fixes a point of the block outside that pair and so maps the block to itself. A block is therefore a union of pairs, and $S_4$ is primitive on the four pairs, so the blocks are the points, the pairs and the whole set. The only proper intermediate field is thus the function field of the conic.

The branch cycle types on the eight sheets are $2^4$ (over $0$), $2^21^4$ (four values) and $21^6$ (four values): $16=2\cdot8-2+2g(W)$ gives $g(W)=1$, as it should. Every local monodromy is an involution, so the Galois closure curve has $2g-2=384(-2+9\cdot\tfrac12)=960$ and genus $481$.

## Program

[single-reading-galois-closure.py](single-reading-galois-closure.py) (flint) prints the $48$ residue certificates and the two Riemann–Hurwitz counts and ends with `PASS 50 checks`.

First posted as a discussion comment on the book repository.
