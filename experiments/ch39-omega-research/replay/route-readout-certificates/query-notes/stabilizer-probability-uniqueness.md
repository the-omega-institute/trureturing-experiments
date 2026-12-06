# Uniqueness of the optimal stabilizer-basis probabilities

Consider the two-prime Fejér channel read once, with an external reference and equal prior probabilities for depth one and any fixed depth $d\ge2$. The criterion is the leading coefficient of the advantage after scaling by $N(H)/H$, taking $H\to\infty$ and then removing the Fejér smoothing. Fix the three-dimensional complement of one joint eigenstate of the Pauli label group $L=\{0,1,4,5\}$. Pauli translation allows the missing character to be chosen trivial. Group averaging the reduced signal density matrix leaves three diagonal probabilities $p_1,p_2,p_3$ in nontrivial character order $1,2,3$. The previous calculation certifies that this group uniquely wins among the fifteen possible maximal commuting groups. [Support optimization and interval certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/f4166d71357207c1c65399a4b6834f7d2ab14e1e/experiments/ch39-omega-research/replay/route-readout-certificates/query-notes/stabilizer-reference-optima.md)

**Proposition.** For each of its four missing characters the maximizing stabilizer-basis probability distribution is unique, and each of its three probabilities is strictly positive. With the same translation convention the four distributions agree. The coefficient strictly exceeds the maximum over the boundary of the probability simplex.

## Strictness in one of the four cosets

Write $D_p=\operatorname{diag}(\sqrt{p_i})$. The previous decomposition gives $F(p)=\frac14\sum_c\|D_p H_c D_p\|_1$, with $c$ running over the four cosets of $L$. The coset represented by $2$ consists of the ordered labels $2,3,6,7$. Denote the marginal eigenvalues by $a_i=\lambda_{2,i}$ and $b_i=\lambda_{3,i}$, with $a_0=b_0=0$ and nonidentity axes ordered by increasing eigenvalue. Taking the Walsh transform of the weights $(a_i+b_j)/16$ gives

$$
H_2=\begin{pmatrix}m&0&r\\0&m&t\\r&t&m\end{pmatrix},\qquad
(m,r,t)=\frac18(a_1+b_2+b_3,-a_1,b_2-b_3).
$$

The mixed Walsh term vanishes exactly by additivity of the weights. The certified marginal intervals give $0.004<m<0.005$, $0.018<r<0.019$, and $-0.007<t<-0.006$. The three eigenvalues are $m,m\pm\sqrt{r^2+t^2}$. Exactly one is negative. For every strictly positive $p$, the congruence $A=D_pH_2D_p$ preserves this inertia. Write $\lambda<0$ for its negative eigenvalue and $z$ for a corresponding vector. The first two equations are
$$
(mp_i-\lambda)z_i=-h_i\sqrt{p_i p_3}\,z_3,\qquad (h_1,h_2)=(r,t).
$$
Each denominator is positive. If $z_3=0$, both other coordinates vanish. Thus the negative eigenline has nonzero entries in all three coordinates.

For any Hermitian $A=A_+-A_-$, write its spectral parts $A_\pm\ge0$. For any diagonal $E\ge0$ one has
$$
\|EAE\|_1\le\operatorname{tr}(E|A|E).
$$
Equality requires and suffices that the positive operators $EA_+E$ and $EA_-E$ have orthogonal ranges. Indeed the positive-sign measurement attains the sum of the two traces exactly when its positive space contains the support of the first and its nonpositive space contains the support of the second, assigning null directions freely. Equivalently $A_+^{1/2}E^2A_-^{1/2}=0$, by factoring the two operators. In the coset above this means $E^2z$ lies on the line spanned by $z$, since $A$ is nonsingular and its positive spectral space has codimension one. A diagonal operator with such an eigenvector is scalar.

Apply the inequality in all four cosets at a fixed interior $p$, with $A_c=D_p H_c D_p$ and $E=D_qD_p^{-1}$ for any probability vector $q$. It gives the affine upper bound
$$
F(q)\le U_p(q)=\frac14\sum_i q_i\sum_c\frac{(|A_c|)_{ii}}{p_i},\qquad F(p)=U_p(p).
$$
In the coset $c=2$ equality forces $q_i/p_i$ constant over all $i$, hence $q=p$. Given distinct $q,q'$ whose strict convex combination $p$ lies in the interior, taking the same convex combination of their strict inequalities yields $F(p)>\alpha F(q)+(1-\alpha)F(q')$.

## Excluding the boundary

Every boundary distribution has at most two joint characters in its support. Their ratio is trivial on a nonzero element of $L$. The corresponding common eigenspace of its nonidentity Pauli contains both characters and has dimension two. A single supported character also lies in such an eigenspace. The preceding interval certificate bounds every boundary value by $0.02784147550007781$, while the interior trial probabilities $(7,14,19)/40$ attain more than $0.02866518894$. Continuity on the compact simplex provides a maximizer. All maximizers are interior, and a midpoint of two distinct maximizers would improve upon them by strict concavity. Pauli translation transports this conclusion between missing characters.

One can characterize the interior solution by three equal diagonal sums $\sum_c (|D_p H_c D_p|)_{ii}/p_i$. To see necessity, vary $p$ in an interior simplex direction. Each congruence has constant rank there, and differentiating the trace norm on its nonzero spectrum gives precisely the displayed supporting slope up to the common factor $1/4$. Equal slopes suffice by the affine bound. The cited rational distribution supplies an interval witness for the value. Uniqueness here concerns the three probabilities after averaging over $L$. The possible coherences of optimal reduced states before that averaging remain a separate question.
