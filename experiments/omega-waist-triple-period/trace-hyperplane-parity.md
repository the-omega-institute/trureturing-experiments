# Three-point parity on finite-field trace supports

A cyclic clock can lose its midpoint labels under three-point parity compression even when every crossing lacks an antipodal partner. For a trace hyperplane in a field of $2^d$ elements, $d\ge4$, the entire parity record determines exactly the binary moments of degree at most two. The rank is $1+(d-1)+\binom{d-1}{2}$. At period $124$ the support has 16 unpaired crossings and admits 32 labelings per parity record. This gives a counterexample to dropping the arithmetic hypothesis from the positive bound for $4r^m$ with two through $2r-2$ unpaired sites. [Earlier recovery theorem for periods $4\cdot3^m$](https://github.com/the-omega-institute/trureturing-experiments/blob/0ddf1133857fb42e88d2b44e683b33b8ed30aa67/experiments/omega-waist-triple-period/midpoint-parity-proof.md)

## Observation and rank

Let $F=\mathbb F_{2^d}$, $q=2^d-1$, and choose a generator $\alpha$ of $F^\times$. Take any clock period $p$ divisible by $4q$. Embed the odd subgroup of order $q$ into $\mathbb Z/p\mathbb Z$ by mapping $i$ to $(p/q)i$, and identify $i$ with $\alpha^i$ on this subgroup. Denote the absolute trace by $\operatorname{Tr}$ and put $L_u(x)=\operatorname{Tr}(ux)$. Take the crossing support to be the image of $H=\{x:L_1(x)=1\}$. It has $2^{d-1}$ crossings. The antipode has order two, so it sends the odd subgroup to a disjoint coset.

For a binary label $e:H\to\mathbb F_2$, let
$$
G_e(a,b)=\#\{i:i,i+a,i+b\in H,\ e(i)\ne e(i+a)\},
$$
where indices in $H$ refer to its image on the clock. Queries with either offset outside the odd subgroup have zero count. For offsets in it, express $a,b$ in subgroup coordinates and write $v=\alpha^a$, $w=\alpha^b$. Reducing the label inequality modulo two and changing variable from the first site to the second in its second term gives
$$
G_e(a,b)\bmod 2
=\sum_{x\in H}e(x)\bigl(L_v(x)L_w(x)+L_{v^{-1}}(x)L_{w/v}(x)\bigr).
$$
Here $L_v(x)$ and $L_w(x)$ test membership of the next two sites when $x$ is the first site. When $x$ is the second site, the other sites are $x/v$ and $wx/v$.

Define $B_e(v,w)=\sum_{x\in H}e(x)L_v(x)L_w(x)$. Two labelings have the same parity record precisely when their binary difference $e$ satisfies $B_e(v,w)=B_e(v^{-1},w/v)$ for all $v,w\ne0$. The trace pairing is nondegenerate because the trace polynomial is nonzero of degree $2^{d-1}<|F|$, and multiplication by a nonzero element permutes $F$. There is a unique $\mathbb F_2$-linear map $T:F\to F$ with $B_e(v,w)=\operatorname{Tr}(wT(v))$. For fixed $v\ne0$ the equality holds at $w=0$ as well, so nondegeneracy gives $vT(v)=T(v^{-1})$.

Every $\mathbb F_2$-linear endomorphism has a unique expansion $T(X)=\sum_{j=0}^{d-1}t_jX^{2^j}$. These polynomials give linear maps, and their coefficient space and the endomorphism space each have dimension $d^2$ over $\mathbb F_2$. A nonzero polynomial of degree less than $|F|$ cannot represent the zero map, which proves the expansion. In the identity on $F^\times$ the exponents on the two sides are $1+2^j$ and $-2^j$ modulo $q$. Each list has distinct residues. A collision across lists would require $2^j+2^k=2^d-2$, using $0<1+2^j+2^k<2q$. The right side has $d-1\ge3$ nonzero binary digits and the left has at most two. Reducing exponents to $[0,q-1]$ therefore gives a polynomial of degree less than $q$ with $q$ roots and with each coefficient equal to one of the $t_j$. It follows that all $t_j=0$. Conversely $B_e=0$ gives zero parity directly from the displayed row formula.

Put $n=d-1$ and choose affine coordinates on $H$. The restrictions of the $L_v$ to $H$ give all affine linear functions. Indeed $H$ spans $F$ over $\mathbb F_2$ since the differences of its points span $\ker L_1$ and any point of $H$ lies outside that kernel. Thus restriction is injective on the $d$-dimensional space of linear forms, and the space of affine linear functions on $H$ also has dimension $d$. Their products span the functions represented by squarefree polynomials of degree at most two, including the constant and linear terms by multiplication by $1=L_1|_H$.

Consequently the kernel of the parity record is the orthogonal complement, for the binary dot product over $H$, of the degree-at-most-two polynomial functions. Evaluation of squarefree monomials on the binary cube gives a basis, as seen by evaluating at indicators of subsets in inclusion order. Thus the degree-at-most-two space has dimension $1+n+\binom n2$. In fact the kernel consists exactly of the polynomial functions of degree at most $n-3=d-4$. Their products with degree-at-most-two functions have degree at most $n-1$, and every such monomial has even sum on the cube. Their dimension is $\sum_{i=0}^{n-3}\binom ni=2^n-1-n-\binom n2$, the dimension of the orthogonal complement.

## A counterexample at period 124

Use $d=5$, $p=124$ and $\alpha$ the residue of $X$ modulo $X^5+X^2+1$. The crossing positions, represented in $[0,123]$, are
$$
S=\{0,12,20,24,36,40,44,48,52,68,72,80,84,88,96,104\}.
$$
Compare the zero labeling with $L_\alpha|_H$, which marks $20,36,40,44,48,68,80,84$. This label is nonconstant because restriction of linear forms to $H$ is injective and $\alpha\notin\{0,1\}$. Since $d-4=1$, its parity record is identically zero. The integer count $G(4,0)$ is four for the marked labeling and zero for the zero labeling. With three distinct sites the count $G(4,12)$ is two for the marked labeling and zero for the zero labeling. Here the offsets are clock coordinates. The rank is 11 and the kernel is five-dimensional, so each record leaves 32 labelings, or 16 classes under global exchange. In particular $r=31$, $m=1$, and the number of unpaired crossings is $16<62$.

This support is the crossing mask of a cyclic binary endpoint word. Starting from zero, change the endpoint bit exactly at each crossing. The even number of crossings closes the word at the initial bit. In the period-124 embedding the two midpoint types can be chosen separately at each crossing in the two-factor model with a supplied endpoint word. The fixed Hurwitz edge realizes both orders at each crossing, and the prime-tag construction implements the chosen orders as a first-enabled integer return. With 16 crossings, the tagged words visit 248 distinct microscopic states before returning. At the antipodal coarse lag their even and odd deficit numerators are 832 and 848 with common denominator 14 times 124. The phases therefore differ by 2/217. The counterexample applies to the parity map with a supplied periodic endpoint word. An antiperiodic endpoint word would have a crossing mask invariant under the antipodal shift, whereas this support is disjoint from its antipodal translate. The equal-phase 2916 calibration has a separate positive recovery theorem. [Fixed Hurwitz edge and prime-tag rule construction](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#preserving-the-reading-at-each-literal-chiral-half-step)

## Exact checks

The [Rust calculation](trace-hyperplane-parity.rs) enumerates all subgroup offset pairs and constructs each binary query row directly from the support and the inequality. It checks that the polynomial generator visits every nonzero field element before returning to one. It also verifies every claimed zero parity for the nonconstant trace labeling when $d\ge5$, while finding a nonzero exact count. For $d=4,5,6,7,8$ the ranks are $7,11,16,22,29$, respectively, and the nullities are $1,5,16,42,99$.

Run from the repository root with a Rust compiler.

```sh
rustc --edition=2024 -O -C overflow-checks=yes -D warnings \
  experiments/omega-waist-triple-period/trace-hyperplane-parity.rs \
  -o /tmp/trace-hyperplane-parity
/tmp/trace-hyperplane-parity
```
