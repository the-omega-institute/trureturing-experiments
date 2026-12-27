# One fixed reading: eight real tables and their degree-32 field

Supports Appendix J.3.2, proof of `prop-seven-slot-irrational-counts`, third paragraph, and the last sentences of the statement: when the squared unit inner product of anchor one and column five is $1/8$, there are exactly eight conjugate real tables; each has $36,8,20$ directed readings of degrees $1,4,8$; the fixed state has $34,2,8,20$ coefficients of degrees $1,2,8,16$; and the coefficients generate a totally real field of degree $32$ with twelve subfields, whose only quadratic subfield is $\mathbb Q(\sqrt2)$.

The computation uses PARI/GP 2.15.4 with exact arithmetic and is unconditional (`nfsubfields` is a deterministic algorithm that returns all subfields).

## 1. The eight real tables

Work in the basis of the first three anchors, with metric $Q$ (their Gram matrix) and fourth anchor $v=Q^{-1}(G_{14},G_{24},G_{34})^{\mathsf T}$; all four anchors are $Q$-unit. The spectral gap is $7/45$ and the eighth slot is empty, so the three completing unit columns $B$ satisfy $BB^{\mathsf T}=D:=\frac73Q^{-1}-I-vv^{\mathsf T}$. The program checks $\det D=(169/11)^2$ and that $D$ is positive definite. Put $H=D^{-1}$ and $U=Q-H$. The columns of $B$ are $H$-orthonormal, and a column is $Q$-unit exactly when its direction $\ell$ lies on the conic $\ell^{\mathsf T}U\ell=0$. Conversely, since $\operatorname{tr}(DU)=0$ (program), the restriction of $U$ to the $H$-orthogonal plane of an isotropic $\ell$ has trace zero relative to $H$, so its two isotropic lines are $H$-orthogonal. So a completion is a direction $\ell$ on the conic together with an ordering of the two isotropic lines of $U$ in the plane $(H\ell)^\perp$.

The conic has the rational point $\ell_0=(-91313,-109047,131877)$, and projection from it parametrizes the conic bijectively by $x\in\mathbb P^1$ (the tangent direction returns $\ell_0$). The prescribed reading $(e_1^{\mathsf T}Q\ell)^2=\ell^{\mathsf T}Q\ell/8$ gives a quartic $f(x)$ of exact degree four, so no solution sits at $x=\infty$. It is irreducible with four simple real roots, in the intervals $(n/100,(n+1)/100)$ for $n=-2534,-276,-170,-135$. In the plane $(H\ell)^\perp$ with basis $a=(h_3,0,-h_1)$, $b=(0,h_3,-h_2)$, $h=H\ell$, the isotropic lines are $m\pm n\sqrt\Delta$ with $m=a-b\,(a^{\mathsf T}Ub)/(b^{\mathsf T}Ub)$, $n=b/(b^{\mathsf T}Ub)$ and $\Delta=(a^{\mathsf T}Ub)^2-(b^{\mathsf T}Ub)(a^{\mathsf T}Ua)$. On each interval $\Delta>0$ and $b^{\mathsf T}Ub\ne0$ (Sturm). So each real first direction has two real orderings, and there are exactly eight real tables.

## 2. Galois group of the ordered directions

$f$ has factorization types $1+3$ modulo $7$ and $4$ modulo $11$, so its group is $S_4$. Modulo $397$ it splits completely, and $\Delta$ is a nonsquare at exactly one of the four roots, so Frobenius swaps exactly one ordering. Its conjugates give all four swaps, and the field $L=\mathbb Q(x,\sqrt\Delta)$ of ordered directions has Galois closure group $C_2^4\rtimes S_4$. The program computes an absolute octic for $L$ and checks that it is irreducible, so the eight real tables are conjugate.

## 3. Square classes of the column norms

Let $C_5=\ell$, $C_{6,7}=m\pm n\sqrt\Delta$ and $n_i=C_i^{\mathsf T}QC_i$. On the conic $Q$-norm and $H$-norm agree, so the normalized columns $C_i/\sqrt{n_i}$ are the completing unit columns. The program checks $n_5=8(e_1^{\mathsf T}Q\ell)^2$, so $\sqrt{n_5}\in\mathbb Q(x,\sqrt2)$. It also checks that $n_6n_7\in K=\mathbb Q(x)$ is $2\Delta$ times a square of $K$, so $\sqrt{n_7}\in L(\sqrt2,\sqrt{n_6})$. All signed unit inner products $G_{ij}=C_i^{\mathsf T}QC_j/\sqrt{n_in_j}$ therefore lie in $L(\sqrt2,\sqrt{n_6})$, a field of degree at most $32$.

The fixed state of this branch is $R=\frac17\bigl(I+\frac vc(P-pI)\bigr)$ on the seven slots, with $P=pG$, $p=3/7$, $v=7/45$, $c=97/195$, and zero eighth row and column (Appendix J.3.1, proof of `prop-klein64-partial-address-hasse`). Its off-diagonal coefficients on the seven slots are $\frac{13}{679}G_{ij}$, its diagonal is $1/7$ there, and the eighth row and column are zero. Its table of readings has zero eighth row and column, $675/4753$ on the seven active diagonal addresses and $\frac3{4753}G_{ij}^2$ on the other addresses (Appendix J.3.1).

## 4. Degrees of the readings and coefficients

For each pair the program computes the minimal polynomial $\mu$ of $G_{ij}^2\in L$; the degree of $G_{ij}$ is the degree of an irreducible factor of $\mu(z^2)$. The degrees are:

| | anchors $1$–$4$ among themselves | column $5$ with anchor $1$ | column $5$ with anchors $2$–$4$ | columns $6,7$ with the other six | columns $6$ and $7$ |
|---|---:|---:|---:|---:|---:|
| squared reading | 1 | 1 | 4 | 8 | 4 |
| signed entry | 1 | 2 | 8 | 16 | 8 |

Counting the $64$ ordered addresses with the rational diagonal and eighth slot gives $36,8,20$ readings of degrees $1,4,8$ and $34,2,8,20$ fixed-state coefficients of degrees $1,2,8,16$. The degrees are the same for all eight conjugate tables.

## 5. The degree-32 field and its subfields

$G_{16}$ has degree $16$ (its minimal polynomial is $\mu(z^2)$, irreducible), and `polcompositum` with $x^2-2$ returns a single field of degree $32$, so $\sqrt2\notin\mathbb Q(G_{16})$. The coefficient field contains $G_{16}$ and $G_{15}=\pm\sqrt{1/8}$, so it contains this field of degree $32$, and by Section 3 it is contained in a field of degree at most $32$. Hence it is $\mathbb Q(G_{16},\sqrt2)$, of degree exactly $32$. Its defining polynomial (reduced by `polredbest`) has $32$ real roots, so the field is totally real. `nfsubfields` returns twelve subfields, of degrees $1,2,4,8,8,8,16,16,16,16,16,32$, and the only quadratic one is $\mathbb Q(\sqrt2)$.

## Program

[fixed-reading-degree-32-field.gp](fixed-reading-degree-32-field.gp) checks everything above and ends with `PASS 30 checks` (about half a minute):

```sh
gp -q fixed-reading-degree-32-field.gp
```

First posted as a discussion comment on the book repository.
