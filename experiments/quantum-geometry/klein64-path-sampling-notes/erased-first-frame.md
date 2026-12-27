# Recovering an erased first blueprint frame

Supports one passage of section 39.11.1 of *Geometric Intuition for Quantum Computing*: "the gain comes from a small triangle in the local suffix coordinates where first gate $20$ is more likely than gate $21$; for spherical area the optima with zero and one future frame are about $0.03367558$ and $0.03963879$; with the full suffix the optimum lies between $0.0396820572$ and $0.0396820588$; an eight-level register encoding the first frame before the suffix arrives falls strictly short of listing the eight most likely gates after reading the suffix, and matching that coverage would require pairwise orthogonal encodings of ten first gates."

## 1. Setting

A direction in the positive octant is refined by blueprint frames. From columns $(a,b,c)$ the four children are $(a+b,b+c,c+a)$, $(a,a+b,c+a)$, $(b,b+c,a+b)$, $(c,c+a,b+c)$, labeled $0,1,2,3$. A frame is three such steps; the gate with digits $d_1d_2d_3$ in base 4 is $16d_1+4d_2+d_3$. This is the labeling of `replay/blueprint-eight-state-recovery.py`. Gate $w$ has an integer column matrix $W$, $d=|\det W|$ and $h=\mathbf1^{\mathsf T}W$.

The first frame $w$ is erased and the rest of the direction, the tail, is observed. Write the tail as a point $y$ of $\Delta=\{y_i\ge0,\ \sum_iy_i=1\}$ with normalized planar area $\nu$, so that $d\nu=2\,dy_1\,dy_2$. The direction is $Wy/(\mathbf1^{\mathsf T}Wy)$.

**Joint densities.** If directions are distributed by normalized planar area on $\Delta$, the Jacobian of $y\mapsto Wy/(h\cdot y)$ gives the joint density $f_w(y)=d/(h\cdot y)^3$ with respect to $\nu$. If directions are uniform in solid angle on the octant (the maximally mixed qubit conditioned on the octant), radial projection from the plane multiplies by $1/(2\lVert z\rVert^3)$ at the point $z$, and the octant has solid angle $\pi/2$. Hence $f_w(y)=d/(\pi\lVert Wy\rVert^3)$.

**Optimal guess.** On an observed tail cell the best guess is the gate with the largest joint mass, and the success probability is the sum of these maxima over the cells. As the cells refine, the posteriors converge, so with the full tail the optimum is $\int_\Delta\max_wf_w\,d\nu$.

**Masses of triangles.** For a triangle with vertices $y_1,y_2,y_3$ the planar mass of gate $w$ is $\nu(T)\,d/\prod_i(h\cdot y_i)$, equivalently $|\det M|/\prod_i\mathbf1^{\mathsf T}m_i$ for the image columns $m_i=Wy_i$. The spherical mass of columns $a,b,c$ is
$$
\frac4\pi\arctan\frac{|\det(a,b,c)|}{\lVert a\rVert\lVert b\rVert\lVert c\rVert+(a\cdot b)\lVert c\rVert+(b\cdot c)\lVert a\rVert+(c\cdot a)\lVert b\rVert}.
$$

## 2. Planar area: closed form

Gate $w$ beats gate $u$ everywhere if $h_w/d_w^{1/3}\le h_u/d_u^{1/3}$ coordinatewise. Removing dominated vectors leaves gates $21,20,16$, with $(h,d)$ equal to $((1,4,4),1)$, $((4,6,4),2)$ and $((7,7,6),4)$. Gates $37,53$, $36,52$ and $32,48$ have the same vectors as $21$, $20$ and $16$ and the same densities. The vector of gate $16$ exceeds the average of the other two coordinatewise, so gate $16$ never has the largest density.

Put $\alpha=\sqrt[3]2$ and $y=(x,b,1-x-b)$. Then $h_{21}\cdot y=4-3x$ and $h_{20}\cdot y=4+2b$, so gate $20$ beats gate $21$ exactly inside the triangle $T$ given by $x,b\ge0$ and $3\alpha x+2b<4(\alpha-1)$, with intercepts $x_0=4(\alpha-1)/(3\alpha)$ and $b_0=2(\alpha-1)$. Gate $21$ has total mass $1/16$. On $T$, $\nu(T)=x_0b_0$, the products of $h\cdot y$ over the vertices are $16(4+2b_0)=64\alpha$ for gate $20$ and $16(4-3x_0)=64/\alpha$ for gate $21$, so the gain is
$$
x_0b_0\Bigl(\frac{2}{64\alpha}-\frac{\alpha}{64}\Bigr)=x_0b_0\,\frac{\alpha(\alpha-1)}{64}=\frac{(\alpha-1)^3}{24}.
$$
So the full-tail optimum is $1/16+(\alpha-1)^3/24$. With no tail the optimum is the largest first-frame mass, $1/16$. With one tail frame $V$ it is $\sum_V\max_w(\text{mass of }WV)=552229/8736000$.

## 3. Spherical area

With no tail and with one tail frame, the same maxima of spherical masses give about $0.03367558$ and $0.03963879$.

**Full tail.** Equal pairs $(W^{\mathsf T}W,d)$ give equal densities, which leaves 22 classes. Refine $\Delta$ by planar midpoints. At depth $\ell$ a cell has an integer column matrix $V$ with column sums $2^\ell$, and for $y=V\lambda/2^\ell$ in the cell, $\lVert Wy\rVert^2=\lambda^{\mathsf T}G\lambda/4^\ell$ with $G=V^{\mathsf T}W^{\mathsf T}WV$. If the six distinct entries of $G_w/d_w^{2/3}$ are no larger than those of $G_u/d_u^{2/3}$, then $f_w\ge f_u$ on the whole cell; the comparison uses cubes and integer cross products. When one class remains, the cell contributes the spherical mass of $WV$ exactly. At depth 13 a cell with several remaining classes contributes at least the largest single mass and at most $\max_w2^\ell d_w/(\pi m_w^{3/2})$, where $m_w$ is the smallest entry of $G_w$, because $\lambda^{\mathsf T}G\lambda$ is a convex combination of the entries. With outward-rounded 160-bit Arb arithmetic this settles 38,067 cells and truncates 19,054, and the integral lies strictly between $0.0396820572$ and $0.0396820588$.

## 4. The strict gap of an eight-level register

**Theorem.** *Encode the first gate $i$ in a state $\rho_i$ on an eight-dimensional space before the tail arrives, and choose a measurement $\{E_i\}$ depending on the tail. The success probability is strictly smaller than $U_8=\int_\Delta(\text{sum of the eight largest }f_i)\,d\nu$, the probability that a list of eight gates chosen after reading the tail contains the first gate. The loss exceeds $3\times10^{-18}$.*

**Proof.** At a tail $y$ put $p_i=\operatorname{tr}(E_i\rho_i)\in[0,1]$. Then $\sum_ip_i\le\operatorname{tr}\sum_iE_i=8$ and the success density is $\sum_ip_if_i$. Let $I_7$ be the seven gates with the largest densities, $f_{(8)}$ the eighth value and $g=f_{(7)}-f_{(8)}$. Then
$$
\sum_ip_if_i\le\sum_{i\in I_7}p_if_i+\Bigl(8-\sum_{i\in I_7}p_i\Bigr)f_{(8)},
$$
and the top-eight sum exceeds the right side by $\sum_{i\in I_7}(1-p_i)(f_i-f_{(8)})\ge g\sum_{i\in I_7}(1-p_i)$.

Let $A=\{1,2,3\}$, $B=\{5,9,13\}$, $C=\{16,32,48\}$. The program certifies three closed squares in the coordinates $y_1,y_2$:

| Square center $y$ | Half-side | Top seven gates | Gap lower bound |
| --- | ---: | --- | ---: |
| $(1,3,1)/5$ | $10^{-3}$ | $\{0\}\cup A\cup B$ | $5.61\times10^{-4}$ |
| $(1,16,1)/18$ | $10^{-4}$ | $\{0\}\cup B\cup C$ | $1.24\times10^{-5}$ |
| $(1,32,1)/34$ | $10^{-5}$ | $\{0\}\cup A\cup C$ | $2.89\times10^{-7}$ |

A point of a square is a convex combination of its four rational vertices $v_j$, so $\lVert Wy\rVert^2$ lies between the smallest and the largest of the ten inner products $\langle Wv_j,Wv_k\rangle$. Substituting in $f_i$ bounds every density on the square, and the gap is the smallest lower bound in the top seven minus the largest upper bound outside it.

Among the ten gates $\{0\}\cup A\cup B\cup C$ some pair has $\operatorname{tr}(\rho_i\rho_j)\ge1/36$. Indeed $S=\sum\rho_i$ has trace 10, so $\operatorname{tr}S^2\ge100/8$, while $\sum_i\operatorname{tr}\rho_i^2\le10$; the remaining $2.5$ is twice the sum over 45 pairs. For that pair the fidelity satisfies $F(\rho_i,\rho_j)^2\ge\operatorname{tr}(\rho_i\rho_j)$, since the trace norm dominates the Frobenius norm. By the Fuchs–van de Graaf inequality the trace distance is at most $\sqrt{1-1/36}=\sqrt{35/36}$ (Watrous, *The Theory of Quantum Information*, Chapter 3). So $p_i+p_j\le\operatorname{tr}(E_i\rho_i)+\operatorname{tr}((1-E_i)\rho_j)\le1+\sqrt{35/36}$. Every pair of the ten gates lies in the top seven of one square. On that square the loss density is at least $g(1-\sqrt{35/36})$. The square has $\nu$-measure $8\cdot(\text{half-side})^2$. The smallest of the three products of measure and gap, times $1-\sqrt{35/36}$, exceeds $3\times10^{-18}$. $\square$

If the ten encodings were pairwise orthogonal the argument would not apply, but ten pairwise orthogonal states do not fit in eight dimensions. This is the sense of the book's remark that matching the coverage would require pairwise orthogonal encodings of ten first gates.

## 5. What the program checks

`erased-first-frame.py` (python-flint 0.9.0) reuses the geometry of `replay/blueprint-eight-state-recovery.py`. It checks the planar masses of the 64 frames, the undominated gates and their equal companions, the comparison for gate 16, the values $1/16$ and $552229/8736000$, and the gain $(\alpha-1)^3/24$. It encloses the spherical optima with zero and one tail frame and the full-tail integral, and reports the numbers of settled and truncated cells. It certifies the three squares, the pair covering, the bound $1/36$ and the final loss. It prints `PASS 17 checks` in a few seconds.

First posted as three discussion comments on the book repository.
