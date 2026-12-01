# The complete two-readhead copy table at 64 cells

Let $H$ be the only shared random variable. Given $H$, the two readheads make independent draws on $M$ cells. Both marginal laws are uniform, $u=\mathbf1/M$. The target is the entire joint probability matrix
$$
 J_\lambda=(1-\lambda)uu^\top+(\lambda/M)I.
$$
Two four-register preparations give $\lambda_1=2/5$ and $\lambda_2=4-\sqrt{66/5}$. For the full inverse-square positive-zero law under RH, **both complete 64-cell tables are attainable with the same conditional kernel at both heads**. For the prescribed five-point law and $M\ge2$, allowing arbitrary left and right kernels, the first complete table is attainable exactly at $M=2$, the second exactly at $M=2,3$. [Two preparations and five weights](https://github.com/the-omega-institute/trureturing-experiments/blob/8f1e2961659d2372864a31d6b27a9ede0401ed96/experiments/ch39-omega-research/replay/ch39-seven-clock-register-minimum.py) · [Agreement probabilities and their resolution cutoffs](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7311921369)

**A common kernel for the full 64-cell table.** Write $w_i=1/(S_2\gamma_i^2)$ for the normalized mass of the $i$th positive zero occurrence, with multiplicities distinguished. Set $M=64$, $\lambda=2/5$, $t=\lambda/M$. Each signal label $h$ has a designated cell $j(h)$, mass $w_h$ and coefficient $0\le\alpha_h\le1$. Several labels with the same read law may be treated as one group. The signal coefficients will satisfy
$$
 \sum_{h:j(h)=j}w_h\alpha_h^2=t \quad(1\le j\le64).
$$
Take $a_j=\sum_{j(h)=j}w_h\alpha_h$, $A=\sum_ja_j$, $v=a-Au$ and $b=(u-a)/(1-A)$. A signal group's conditional probability vector is $p_h=\alpha_h e_{j(h)}+(1-\alpha_h)b$. First give every reserve label the common law $b$. The mean of all the kernels is $u$. With $Z_h=\alpha_h(e_{j(h)}-b)$ on signals and $Z_h=0$ on reserves, their covariance is
$$
 E[Z_hZ_h^\top]-(EZ_h)(EZ_h)^\top
 =t(I-\mathbf1\mathbf1^\top/M)-(1-\lambda)(u-b)(u-b)^\top .
$$
Indeed $E[Z_hZ_h^\top]=t\sum_j(e_j-b)(e_j-b)^\top$ and $EZ_h=u-b=v/(1-A)$. To complete the covariance, split the reserve labels into two groups of prescribed masses $r_+,r_->0$, $r=r_++r_-$, and put $c=(1-\lambda)/(1-A)^2$. The two reserve laws are
$$
 b+\sqrt{c r_-/(r r_+)}\,v,\qquad b-\sqrt{c r_+/(r r_-)}\,v.
$$
The weighted shifts have mean zero and contribute exactly $c vv^\top$ to the second moment. Nonnegativity of these vectors and of $b$ therefore suffices.

The first four zero occurrences form the negative reserve of mass $r_-=\sum_{i=1}^4 w_i$. Occurrences 5 through 22 have distinct signal cells. Partition the entire tail starting at occurrence 23 into 46 equal groups of mass $W$, a positive reserve of mass $r_+=0.0054$, and a group of mass $z=0.00275$, where $46W=1-\sum_{i=1}^{22} w_i-r_+-z$. The group $z$ joins the cell of occurrence 5 using $\alpha=1$, and occurrence 5 uses $\alpha_5=\sqrt{(t-z)/w_5}$. Each of occurrences 6 through 22 uses $\sqrt{t/w_i}$. Each of the 46 ordinary groups gets a separate cell and uses $\sqrt{t/W}$. This gives the required second moment $t$ in all 64 cells.

To check the infinite partition, start with the 48 stated capacities, place each occurrence 23 through 300 in a largest approximate gap, and verify every chosen fit by an outward-rounded interval comparison. The last indexed height exceeds 500. For every remaining height $Y$, the explicit zero-count bound gives $N(2Y)-N(Y)>357.96508>4\cdot48$. Every occurrence in $(Y,2Y]$ is still unplaced and has weight at least one quarter of the current weight. Thus some gap fits the current weight. Their limiting total capacity is zero. Arb at 160 bits gives $W\approx0.00625102003874331>t$. The smallest entries of $b$ and of the two reserve laws respectively exceed $0.00194105$, $0.00064780$ and $0.00014304$. The 4,096 entries are given exactly by the covariance identity. For any $0\le\lambda'\le2/5$, use $u+\sqrt{\lambda'/\lambda}(p_h-u)$ at both readheads. Their marginals remain uniform and their joint matrix is $J_{\lambda'}$. This gives the second preparation. [Explicit zero count, Corollary 1.2](https://arxiv.org/pdf/2107.06506) · [Normalization and infinite packing](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7311921369)

**Complete-table cutoffs for the five-point law.** Index the five weights in the order of occurrences $(1,34,37,164,238)$. At $M=2$, uniform margins determine a two-by-two joint table from its diagonal sum. Both target diagonal sums are attainable by the five labels. At $M=3$, aggregate these labels into groups of weights $W=(w_1+w_2+w_4,w_3,w_5)$. At group $j$ take respectively the two laws
$$
 u+\frac{\min W}{W_j}(e_j-u),\qquad u+\frac{1}{3\max W}(e_j-W).
$$
These are nonnegative probability vectors with uniform marginals. Their covariance is $(\min W)/(3\max W)(I-\mathbf1\mathbf1^\top/3)$ because $\sum_j(e_j-u)(e_j-W)^\top=I-\mathbf1\mathbf1^\top/3$. Hence $\lambda=\min W/\max W>0.389>\lambda_2$ is attained, and mixing either conditional law privately with $u$ gives $J_{\lambda_2}$.

For $M=3$ and $\lambda=2/5$, the diagonal entries are $30/150$ and the other six entries are $10/150$. The largest two atoms have weights greater than $84/150$ and $33/150$. Their left and right conditional vectors $p,q,r,s$ would therefore satisfy
$$
 84p_iq_j+33r_is_j\le\begin{cases}30&i=j,\\10&i\ne j.\end{cases}
$$
The following integer interval certificate excludes all such four probability vectors, with no assumption that left and right kernels agree. Scale vector coordinates by $N=4096$ and start with $[0,N]$ for each. A common cell permutation sorts $p$ in decreasing order. Repeatedly narrow each coordinate interval by its three-coordinate sum $N$ and this order, and narrow every upper endpoint by the nine product inequalities. For example, with scaled lower endpoints $p_i^-,q_j^-,r_i^-,s_j^-$ and $C=30$ or $10$, a positive $q_j^-$ gives the upper endpoint $\lceil(CN^2-33r_i^-s_j^-)/(84q_j^-)\rceil$ for $p_i$. The other factors use the same inequality in their respective directions. Discard any interval box violating a sum, an endpoint or a product of lower endpoints. At a fixed point, bisect the first widest remaining interval at its integer midpoint, retaining the shared endpoint in both halves. This covers all real vectors. The recursion visits 1,927 boxes and discards every branch before any unresolved box can reach width one.

For $M\ge4$, deleting $d<M$ large atoms from a sum of rank-one conditional tables gives $\lambda(M-d)/M\le\sum_{\rm undeleted}w_i$. Indeed the nuclear norm of each remaining term is at most its weight and the optimal rank-$d$ approximation to $J_\lambda$ in nuclear norm has error $\lambda(M-d)/M$. Taking $M=4,d=3$ gives $\lambda\le4(w_1+w_4)<0.350<\lambda_2$. For $M=5,d=4$ the upper bound is $5w_1<0.000002$. For $M>5$ the required matrix has rank $M$ and the five-atom model has rank at most five. The one-cell case is deterministic. The two-readhead results concern conditional independent draws from fixed label kernels, and do not impose a dynamics on the readout. [Five-point spectrum](https://github.com/the-omega-institute/trureturing-experiments/blob/8f1e2961659d2372864a31d6b27a9ede0401ed96/experiments/ch39-omega-research/replay/ch39-seven-clock-register-minimum.py)

The numerical and integer certificates run together with `python3 ch39-sixty-four-copy-table.py` and python-flint 0.9.0. [64-cell construction](ch39-sixty-four-copy-table.py) · [Integer interval exclusion](ch39-five-atom-cell-boxes.py) · [Two-cell specialization of the three-head witness](ch39-three-common-readers.md)
