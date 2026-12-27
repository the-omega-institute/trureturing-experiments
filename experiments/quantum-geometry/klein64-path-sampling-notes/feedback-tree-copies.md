# Copies needed to run a feedback tree

This note supports the part of Appendix J.2 on "Keeping the feedback frame while recording addresses". It proves the size of the smallest batch, the ratio $1/8^7$ of success probabilities, the lower bound $\sum_{j\le k}4^j+4^k$ for repeated trials, and the upper bounds $O(4^k)$ for rates 0 and 1, $O((2+4\sqrt2)^k)$ in general and $O(4^k)$ for translation-invariant row marginals. Program: [feedback-tree-copies.py](feedback-tree-copies.py).

## 1. The task

Let $d=8$. The input is an unknown real $d\times d$ matrix $B$ with $\lVert B\rVert_F=1$, given as independent copies of the pure state $\sum B_{ia}|i,a\rangle$. For $c\in[0,1]$ let $D_c$ multiply the off-diagonal entries of a matrix by $c$. A *step* sends $P$ to $D_c(PP^{\mathsf T})$. Start with $P_0=B$. At step $j=1,\dots,k$ the rate $c_j$ may depend on the addresses read so far. It gives the frame $P_j$. Then an address $(x,y)$ is read with probability $(P_j)_{xy}^2/s_j$, where $s_j=\lVert P_j\rVert_F^2$. At the end the pure state $P_k/\lVert P_k\rVert_F$ of the path must be delivered. This rule of successive probabilities is called the *required law*. The entries of $P_j$ are homogeneous polynomials of degree $2^j$ in $B$, and $s_j>0$ for $B\ne0$ because $\operatorname{tr}P_j=s_{j-1}$.

Two facts are used throughout.

- $D_c=c\,\mathrm{id}+(1-c)D_0$ is an average of conjugations by diagonal sign matrices. So it is completely positive and does not increase the operator norm.
- From two copies of the pure state $P$ one gets $PP^{\mathsf T}$ by projecting the two column registers on the maximally entangled state. The filter with factor 1 on equal and $c$ on different labels then gives $D_c(PP^{\mathsf T})$. Both succeed with positive probability. So $2^j$ copies of $B$ give $P_j$ with positive probability when $c_1,\dots,c_j$ are fixed.

After the first rate 0 all frames are diagonal and later rates have no effect. The *effective list* of a history of length $j$ is $(c_1,\dots,c_j)$ cut off after its first zero. Let $m_j$ be the number of different effective lists of the histories of length $j$ that have positive probability for some $B$.

## 2. The smallest batch

**Theorem 1.** *Suppose at most $n$ copies are used, success may fail to occur but has positive probability for every $B$, and given success the required law holds and the frame of the path is delivered. The least possible $n$ is*

$$
n_{\min}=\sum_{j=1}^{k-1}2^jm_j+2^{k+1}m_k .
$$

**Construction.** Prepare one frame $P_j$ for each effective list at each $j<k$ and two for each list at $j=k$. Accept if all preparations succeed. Follow the path, read the address in the frame of the current list, and deliver the second copy at the last step. Each reading uses a frame that has not been touched, so the required law holds.

**Lower bound.** Read the delivered frame once more, with result $l$. A history with addresses $t_1,\dots,t_k$ and frames $P_1,\dots,P_k$ has, given success, the probability

$$
\frac{(P_k)_l^2\,\prod_{j\le k}(P_j)_{t_j}^2}{s_k^2\,\prod_{j<k}s_j} .
$$

The probability of success and the probability of any event together with success are restrictions to the unit sphere of real homogeneous polynomials of degree $2n$ in $B$. (Pad to $n$ copies.) Let $F$ be the one for success. Then $F$ times the fraction is a polynomial. We show below:

- (a) the norms $s$ for two different pairs (depth, effective list) are coprime. This includes the same effective list at two different depths, such as $(0)$ at depths 1 and 2,
- (b) an entry $(P_j)_t$ that is not identically zero is coprime to every norm $s$.

So $F$ is divisible by $s_k^2\prod_{j<k}s_j$ for every history. By (a) it is divisible by the product of all $s$ for lists of length $j<k$ and of all $s^2$ for lists of length $k$. The degree of $s$ at depth $j$ is $2\cdot2^j$. Hence $2n\ge\sum_{j<k}2^{j+1}m_j+2\cdot2^{k+1}m_k$. $\square$

**Proof of (a) and (b).** Restrict $B$ to the following linear space. Two *active* rows have free entries in the first two columns. A third row has a single entry $u$ in the third column. All other entries are zero. The frames split into the active block and a single entry $u^{2^j}$, so $s=u^{2^{j+1}}+\alpha$, where $\alpha$ is the squared norm of the active block and depends only on the active rows.

*Same depth, different lists.* We show that the polynomials $\alpha,\alpha'$ differ. Then the two monic polynomials in $u$ differ by a nonzero constant of the field of rational functions in the active entries, so they are coprime. Take active rows with Gram matrix $\left(\begin{smallmatrix}1&z\\z&t\end{smallmatrix}\right)$. Every $t>z^2$ occurs. Put $b_i=2^{i-1}$, $w_i=(c_1\cdots c_i)^2$ and $\sigma_i=(1-t^{b_i})/(1-t)$. To first order in $z$ the active block of $P_i$ has the diagonal $1,t^{b_i}$ and the off-diagonal entry $z\sqrt{w_i}\,\sigma_i$, because the off-diagonal entry is multiplied by $c_{i+1}(1+t^{b_i})$ at each step. Its square is added to both diagonal entries at the next step, and each later squaring doubles the exponent. So the coefficient of $z^2$ in $\alpha$ at depth $j$ is

$$
H_j(t)=\sum_{i<j}2^{j-i}w_i\,\sigma_i^2\,\bigl(1+t^{2^j-2^i}\bigr)+2w_j\sigma_j^2 .
$$

Multiply by $(1-t)^2$. Below degree $b_j$ the powers $t^{2^j-2^i}$ do not contribute, and $(1-t^{b_i})^2=1-2t^{b_i}+t^{b_{i+1}}$. The coefficient at $t^{b_i}$ for $i<j$ is $-2^{j-i+1}w_i$ plus a multiple of $w_{i-1}$. So $w_1,\dots,w_{j-1}$ can be read off in turn, and then $w_j$ from the constant term. The $w_i$ determine the rates up to the first zero. So $H_j$ determines the effective list.

*Different depths $j<l$, with equal or different lists.* A common root $u$ would give $\alpha'=-u^{2^{l+1}}=-(\alpha)^{2^{l-j}}$ as an identity of polynomials in the active entries, since the exponent $2^{l-j}$ is even. But $\alpha$ and $\alpha'$ are positive for nonzero real rows.

*Return to all $B$.* Both restricted norms are monic in $u$. So a common factor in the full polynomial ring of the restricted variables is also trivial. Factors of homogeneous polynomials are homogeneous. A common factor of positive degree on the whole space would restrict to a common factor that is zero or has the same degree. It is not zero because the restricted norms are not. This is a contradiction.

*Proof of (b).* Choose the active rows so that they contain the indices of $t$. If $t$ is off the diagonal and the entry is not identically zero, then all rates so far are positive. So the entry is positive for positive active rows with one common positive column. It depends only on the active rows. A common factor with a polynomial that is monic in $u$ would have degree 0 in $u$ and divide 1. Return to all $B$ as before. $\square$

**Corollary (success on a smallest batch).** If $n=n_{\min}$, then $F$ and the product in the proof have the same degree. So the success probability is $\gamma\prod_{j<k}\prod s\cdot\prod s^2$ with a constant $\gamma>0$ that does not depend on $B$. For two steps with fixed rates it is $\gamma s_1s_2^2$, of degree 20 with $n_{\min}=10$. For $B=E_{00}$ we have $s_1=s_2=1$. For $B=1/\sqrt8$ we have $P_1=1/8$ and $P_2=1/64$ times the identity, so $s_1=1/8$ and $s_2=1/8^3$. The ratio is $1/8^7$.

## 3. A lower bound for repeated trials

Now copies are taken one at a time, partial results may be kept, and the number $T$ of copies is random. The task must be completed with probability one for every $B$.

**Theorem 2.** *At $B_0=1/\sqrt8$ the expected number of copies is at least $\sum_{j=1}^k4^j+4^k$. If only the last frame is required, it is at least $4^k$.*

**Proof.** Let $h$ be a real diagonal matrix with $\operatorname{tr}h=0$ and $\lVert h\rVert_F=1$, and $B(\theta)=B_0\cos\theta+h\sin\theta$. Diagonal frames are not affected by the rates. So $P_j$ is diagonal with entries proportional to $B_{ii}^{2^j}$ on every path. Read the last frame once more. The $k+1$ results are independent on this family. At $\theta=0$ the result at step $j$ is uniform on eight diagonal cells, with derivative $2\cdot2^jh_i/\sqrt8$. Its Fisher information is $\sum_i8\cdot4\cdot4^jh_i^2/8=4\cdot4^j$. In total the information is $4\bigl(\sum_j4^j+4^k\bigr)$. If only the last frame is required, it is $4\cdot4^k$.

*Information of a truncated run.* Let $E=\mathbb E_{0}T$. Stop the run at the latest after $n$ copies. Keep all records and purify every operation. Before each new copy the state splits into a stopped and an active part. The active part is tensored with $B(\theta)$ and the stopped part with a fixed vector. Since $\langle B,B'\rangle=0$ and $\lVert B'\rVert=1$, the squared norm of the derivative of the total state increases by exactly the probability of being active. So at $\theta=0$ it is $\mathbb E_0\min(T,n)\le E$. For an effect with probability $p=\lVert M\Psi\rVert^2$ the Cauchy–Schwarz inequality gives $(p')^2/p\le4\lVert M\Psi'\rVert^2$. So the information of any measurement is at most $4E$.

*Removing the truncation.* If $E=\infty$ there is nothing to prove. Otherwise $h(m)=\sup_{r\ge m}r\Pr_0(T>r)\to0$. For small $u=|\theta|$ let $m=\lfloor u^{-1/2}\rfloor$, $\beta=\sqrt{h(m)}+u^{1/4}$ and $n=\lceil\beta/u\rceil$. Then $n\ge m$, $nu^2=o(u)$ and $\Pr_0(T>n)\le h(m)/n\le\sqrt{h(m)}\,u=o(u)$. The event $T>n$ is an effect on $n$ copies. Square roots of probabilities change by at most $\lVert B(\theta)^{\otimes n}-B_0^{\otimes n}\rVert=\sqrt{2-2\cos^n\theta}\le\sqrt n\,u$. So $\Pr_\theta(T>n)=o(u)$ as well. Hence the probability $p(\theta)$ of a fixed word of results differs from the probability $f_n(\theta)$ of the word in the truncated run by $o(u)$, at $0$ and at $\theta$. The first and second derivatives of the $n$-fold product have norms $\sqrt n$ and $\sqrt{3n^2-2n}$, so $|f_n''|\le(2+2\sqrt3)n$. Therefore $p(\theta)-p(0)=\theta f_n'(0)+o(u)$, that is $f_n'(0)\to p'(0)$ along $n=n(\theta)$. The bound $\sum_{\text{words}}f_n'(0)^2/f_n(0)\le4E$ holds for all $n$. In the limit the information of the $k+1$ results is at most $4E$. $\square$

## 4. Upper bounds for repeated trials

**Lemma (local filter).** *Let $Q$ be a homogeneous polynomial map of degree $N$ with real coefficients from $\mathbb C^m$ to a finite-dimensional space. Assume there are $A\ge1$ and $G\ge N$ such that for all real unit vectors $v$ and complex $z$*

$$
Q(v)\ne0,\qquad\lVert Q(v+z)\rVert\le A\,\lVert Q(v)\rVert\,e^{G\lVert z\rVert}.
$$

*Then there is an instrument that turns copies of a real unit vector $B$ into $Q(B)/\lVert Q(B)\rVert$ exactly, up to sign, with probability one, using at most $C(A,m)\,G^2$ copies on average.*

**Proof.** Put $n=\lceil e^2G^2\rceil\ge N$.

*The filter at $v$.* On the symmetric subspace of $(\mathbb C^m)^{\otimes n}$ let $K_v$ be the linear map with $K_v(x^{\otimes n})=\langle v,x\rangle^{n-N}Q(x)$. Write $x=\tau v+z$ with $z\perp v$ and $Q(\tau v+z)=\sum_l\tau^{N-l}Q_l(z)$ with $Q_l$ homogeneous of degree $l$. For a unit vector $z$, Cauchy's formula for $\zeta\mapsto Q(v+\zeta z)$ on the circle of radius $l/G$ gives $\lVert Q_l(z)\rVert\le A\lVert Q(v)\rVert(eG/l)^l$ for $l\ge1$. Let $Q_l(z)=\mathcal A_lz^{\otimes l}$ on the symmetric power of $\mathbb C^{m-1}$, whose dimension is $h_l=\binom{m-2+l}l$. The average of $|z^{\otimes l}\rangle\langle z^{\otimes l}|$ over the unit sphere is $1/h_l$ times the identity, by irreducibility. So $\lVert\mathcal A_l\rVert_{HS}^2=h_l\,\mathbb E\lVert Q_l(z)\rVert^2$. In the decomposition of the symmetric subspace by the degree $l$ in $z$, the component of $x^{\otimes n}$ is $\sqrt{\binom nl}\,\tau^{n-l}z^{\otimes l}$. Therefore

$$
\lVert K_v\rVert_{HS}^2=\sum_l\frac{\lVert\mathcal A_l\rVert_{HS}^2}{\binom nl}\le C_0\lVert Q(v)\rVert^2,\qquad C_0=1+A^2\sum_{l\ge1}\frac{h_l}{l^l}<\infty .
$$

Here $\binom nl\ge(n/l)^l$ and $n\ge e^2G^2$ were used. So $K_v/(\sqrt{C_0}\lVert Q(v)\rVert)$ is a contraction and can be a branch of an instrument. When this branch occurs on $B^{\otimes n}$, the output is $Q(B)$ up to a factor.

*The pilot.* Estimate each entry of $\rho=|B\rangle\langle B|$ from $\lceil256m^2n\rceil$ separate copies by a measurement with values in $[-1,1]$. The estimate $\hat\rho$ has $\mathbb E\lVert\hat\rho-\rho\rVert_F^2\le1/(256n)$. By Markov's inequality the error is at most $\eta=1/(8\sqrt n)$ with probability at least $3/4$. Let $v$ be a unit eigenvector for the largest eigenvalue of $\hat\rho$. This eigenvalue is at least $1-\eta$. Projecting the eigenvalue equation on $B^\perp$ gives $\sin\angle(v,B)\le\eta/(1-\eta)\le1/(7\sqrt n)$. So $\lVert v-\varepsilon B\rVert\le1/\sqrt n$ for a sign $\varepsilon$.

*Success.* Then $|\langle v,B\rangle|\ge1-1/(2n)$ and $|\langle v,B\rangle|^{2(n-N)}\ge(1-1/(2n))^{2n}\ge1/4$. The assumption at the real unit vector $\varepsilon B$ gives $\lVert Q(v)\rVert\le Ae\lVert Q(B)\rVert$, because $G\le\sqrt n$. So a round of pilot and filter succeeds with probability at least $3/(16C_0A^2e^2)$. Repeat with new copies until it succeeds. The expected number of rounds is bounded in terms of $A$ and $m$, and a round uses $O(m^4n)$ copies. $\square$

**Theorem 3.** *The task can be completed with probability one for every $B$, with expected number of copies at most*

- *(a) $C\,4^k$ if all rates are 0 or 1,*
- *(b) $C\,(2+4\sqrt2)^k$ for arbitrary rates,*
- *(c) $C\,4^k$ for arbitrary rates if $BB^{\mathsf T}$ is known to be invariant under the eight translations of $\mathbb F_2^3$.*

*In (a) and (c) the exponent cannot be improved in the worst case.*

**Reduction.** Follow the path. At step $j$ the rates $c_1,\dots,c_j$ are known. Use the lemma for the polynomial $Q=P_j$ with these rates until it delivers the frame, and read the address. At the last step produce a second frame and deliver it. The delivered state does not depend on the number of attempts, so the required law holds. The cost is of the order of $\sum_{j\le k}G_j^2+G_k^2$, where $G_j$ is the constant of the lemma for step $j$.

**Growth of $P_j$.** Fix a real unit $v$ and put $P_i=P_i(v)$, $x_i=\lVert P_i\rVert_{op}$ and $\ell_i=x_i/x_{i-1}^2\le1$. For a complex $z$ let $e_i=\lVert P_i(v+z)-P_i\rVert_{op}/x_i$, where $P_i(v+z)$ is defined with the plain transpose. Write $P_{i-1}(v+z)=X+Y$ with $X=P_{i-1}$. Then $P_i(v+z)-P_i=D_c(XY^{\mathsf T}+YX^{\mathsf T}+YY^{\mathsf T})$. Apply the completely positive map $D_c$ to the blocks of the Gram matrix of $X$ and $\bar Y$. The result is positive semidefinite. So $\lVert D_c(XY^{\mathsf T})\rVert^2\le\lVert D_c(XX^{\mathsf T})\rVert\,\lVert D_c(\bar YY^{\mathsf T})\rVert\le x_i\lVert Y\rVert^2$. The other cross term is its transpose and $\lVert D_c(YY^{\mathsf T})\rVert\le\lVert Y\rVert^2$. With $\lVert Y\rVert=e_{i-1}x_{i-1}$ and Bernoulli's inequality,

$$
1+e_i\le\Bigl(1+\frac{e_{i-1}}{\sqrt{\ell_i}}\Bigr)^2\le(1+e_{i-1})^{2/\sqrt{\ell_i}} .
$$

Since $e_0\le\lVert z\rVert_F/x_0$ and $\lVert\cdot\rVert_{op}\le\lVert\cdot\rVert_F\le\sqrt d\lVert\cdot\rVert_{op}$, induction gives

$$
\lVert P_j(v+z)\rVert_F\le\sqrt d\,\lVert P_j(v)\rVert_F\,\exp\Bigl(2^j\Pi_j^{1/2}\lVert z\rVert_F\Bigr),\qquad\Pi_j=x_0^{-2}\prod_{i\le j}\ell_i^{-1}.
$$

*(a)* A rate 1 gives $\ell_i=1$. After the first rate 0 the frames are diagonal and $\ell_i=1$ as well. At the first rate 0, let $w$ be a unit eigenvector of $XX^{\mathsf T}$ for the eigenvalue $x_{i-1}^2$. The diagonal entries satisfy $(XX^{\mathsf T})_{hh}\ge x_{i-1}^2w_h^2$, and some $w_h^2\ge1/d$, so $\ell_i\ge1/d$. With $x_0^{-2}\le d$ we get $\Pi_j\le d^2$ and $G_j=8\cdot2^j$. The cost is $O(4^k)$.

*(b)* For $i\ge1$ put $A_i=P_i/x_i$, $t_i=\operatorname{tr}A_i$ and $u_i=\operatorname{tr}A_i^2$, and $u_0=x_0^{-2}$. The trace is preserved by $D_c$, so $\operatorname{tr}P_i=\lVert P_{i-1}\rVert_F^2$, that is $\ell_i=u_{i-1}/t_i$. Hence $\Pi_j=t_j\prod_{i<j}t_i/u_i$. The eigenvalues of $A_i$ are $1$ and numbers $a_2,\dots,a_d$ in $[0,1]$. With $M=(1+\sqrt d)/2$,

$$
M\bigl(1+\textstyle\sum a_l^2\bigr)-\bigl(1+\sum a_l\bigr)=M\sum_l\bigl(a_l-\tfrac1{2M}\bigr)^2\ge0,
$$

because $M-1=(d-1)/(4M)$. So $t_i/u_i\le M$ and $t_j\le d$, which gives $\Pi_j\le dM^{j-1}$ and $G_j^2=4^jdM^{j-1}$. The cost is $O((4M)^k)$ with $4M=2+2\sqrt8=2+4\sqrt2$. These two facts about traces are also checked in Lean and cited in the book.

*(c)* Let $W$ be the orthogonal $8\times8$ Walsh matrix. A translation-invariant matrix has the form $W\operatorname{diag}(p)W^{\mathsf T}$ and constant diagonal. So $D_c$ replaces the vector $p$ by $T_cp$, where $T_cp=cp+(1-c)\bar p$ with the mean $\bar p$. For any complex $Z$ let $q_h(Z)=\sum_m(W^{\mathsf T}Z)_{hm}^2$, $p_1=T_{c_1}q$ and $p_i=T_{c_i}(p_{i-1}^2)$ with entrywise squares. Then $Q_i(Z)=W\operatorname{diag}(p_i(Z))W^{\mathsf T}$ is a homogeneous polynomial map of degree $2^i$ that agrees with $P_i$ on the promised inputs. Use the lemma for $Q_j$.

For the growth bound define $S_{0,h}(Z)=\lVert(W^{\mathsf T}Z)_{h,\cdot}\rVert$ and $S_{i,h}=\bigl(\sum_l(T_{c_i})_{hl}S_{i-1,l}^{2^i}\bigr)^{1/2^i}$. By Minkowski's inequality every $S_{i,h}$ is a seminorm, and it is at most $\lVert Z\rVert_F$. Moreover $|p_{i,h}(Z)|\le S_{i,h}(Z)^{2^i}$ with equality for real $Z$. For a real unit $v$ the mean of $p_1$ is $1/8$, and the mean of $p_i$ is at least the square of the mean of $p_{i-1}$. So $\mu=\max_hS_{i,h}(v)\ge1/\sqrt8$. Therefore

$$
\lVert Q_i(v+z)\rVert_F\le\sqrt8\,(\mu+\lVert z\rVert_F)^{2^i}\le\sqrt8\,\mu^{2^i}(1+\sqrt8\lVert z\rVert_F)^{2^i}\le\sqrt8\,\lVert Q_i(v)\rVert_F\,e^{\sqrt8\,2^i\lVert z\rVert_F}.
$$

So $G_j=\sqrt8\,2^j$ and the cost is $O(4^k)$.

**Sharpness.** In (a) Theorem 2 gives $\Omega(4^k)$. In (c) take all rates 1 and the inputs $W(1/\sqrt8\cos\theta+h\sin\theta)W^{\mathsf T}$ with diagonal $h$ as in Theorem 2. Their row marginals are translation-invariant. The last frame is $W$ times a diagonal matrix with entries proportional to the powers $2^k$ times $W^{\mathsf T}$. Measured in the Walsh basis it has the information $4\cdot4^k$, and the proof of Theorem 2 gives at least $4^k$ copies. For arbitrary rates and inputs the best exponent is not known. $\square$

## What the program checks

It checks the formula for $H_j$ and the recovery of the rates for all 340 lists of length at most 4 with rates in $\lbrace0,\frac13,\frac12,1\rbrace$, the batch sizes 10, 18 and $3\cdot2^k-2$, the values $s_1=1/8$, $s_2=1/8^3$ and the ratio $1/8^7$, the Fisher information $4\cdot4^j$ and the norm of the second derivative. The trace identity and the Walsh recursion are tested exactly on random rational inputs. The three growth bounds are only sampled in floating-point arithmetic, 180 times each. Their proof is above.

First posted as discussion comments on the book repository.
