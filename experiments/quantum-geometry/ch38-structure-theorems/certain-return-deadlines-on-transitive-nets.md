# Nets on which a signal is certain to return by a fixed tick

A signal starts at one node of a net and moves by a unitary step. After every step a detector asks whether the signal is back at its node. On a finite net it comes back sooner or later, and the average number of steps is a whole number. But is there a step by which it is certain to be back? Take a connected net with nonnegative weights whose nodes are all equivalent. The answer depends on the time $\tau$ between two questions. If $\tau$ keeps the different eigenvalues of the net apart, such a deadline exists only on $N=2^r$ nodes. The net must be one of the nets on $\mathbb F_2^r$ in which the weight between two nodes depends only on their sum. Its eigenvalues must lie on an arithmetic ladder and take every place modulo $N$ once. The signal is then certain to be away at the ticks $1,\dots,N-1$ and certain to be back at tick $N$.

The cube of dimension $r$ whose bond weights in the $r$ directions are $1,2,4,\dots,2^{r-1}$ is such a net. For $r=6$ it is a clock with 64 ticks. If the weights sit on $r$ directions in this way, they must be $1,2,4,\dots,2^{r-1}$ up to order, a common factor and odd factors. A square with the weights $1$ and $3$ has four different eigenvalues, but no $\tau$ that keeps them apart gives it a deadline.

This note contains complete written proofs. A program checks finite cases, almost all of them in exact arithmetic.

## 1. The question

Three sections of *Geometric Intuition for Quantum Computing* meet here.

- [Section 7.3](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch07-geometric-time-and-speed-limits.md) defines the monitored return: a unitary step, then the question whether the state has returned. It states when the return is certain by a deadline, as a condition on the orbit of the starting vector.
- [Section 38.5](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s13-single-cosmic-field-and-indra-net.md) models Indra's net by 13 jewels, one centre joined to the 12 vertices of an icosahedron. It counts how many dimensions a jewel can see when signals are mixed by the net again and again.
- [Section 38.6](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s14-self-observation-error-and-maya-projection.md) monitors a rotation of a plane by an angle $\varepsilon$ with $0\lt\varepsilon\lt\frac\pi2$. It finds that no finite sequence of questions exhausts the probability of still being away.

The number of dimensions that a node sees is studied in the neighbouring note [visible-dimension-transitive-nets.md](visible-dimension-transitive-nets.md). If all nodes are equivalent, it is the number of different eigenvalues. A node can see all $N$ dimensions only on $N=2^r$ nodes, and with the weights $1,2,4,8,16,32$ on six directions a node sees all 64. Section 7.3 also shows that the mean time of return is the dimension of the space spanned by the orbit. None of these texts asks which nets have a deadline. Is "never by a fixed step", as in Section 38.6, the rule for nets? Which nets are exceptions?

## 2. Definitions

**The protocol.** Let $E$ be a complex inner-product space of finite dimension, with $\langle\cdot,\cdot\rangle$ linear in the second argument. Let $U$ be unitary on $E$ and $v\in E$ a unit vector, and let $P$ be the orthogonal projection onto $\mathbb Cv$. Put

$$
w_0=v,\qquad w_{n+1}=(I-P)Uw_n,\qquad s_n=\lVert w_n\rVert^2,\qquad a_n=\langle v,Uw_n\rangle,\qquad p_{n+1}=\lvert a_n\rvert^2 .
$$

One step $U$ is called a *tick*. Here $s_n$ is the probability that the detector has answered "no" at each of the first $n$ ticks, and $p_n$ is the probability that the first "yes" comes at tick $n$. The vector $v$ has a **deadline** if $s_n=0$ for some $n$. The least such $n$ is the deadline. The return by this tick is then certain.

An eigenvalue $\mu$ of $U$ is *occupied* if its eigenspace is not orthogonal to $v$. Let $\Pi_\mu$ be the orthogonal projection onto the eigenspace. The number $\lVert\Pi_\mu v\rVert^2$ is the *weight* of $\mu$. The weights of the occupied eigenvalues are positive and add up to 1.

**Nets.** A net is a real symmetric matrix $K$ whose rows and columns are indexed by $N$ nodes. Nodes $x\ne y$ are joined if $K(x,y)\ne0$. The signal at $x$ is the basis vector $\delta_x$ of $\mathbb C^N$. For a time $\tau\gt0$ the step is $U=e^{-i\tau K}$. $\operatorname{spec}K$ is the set of different eigenvalues, $v(K)$ is their number, and $P_\lambda$ is the orthogonal projection onto the $\lambda$-eigenspace. For a node $x$ let

$$
\Lambda_x=\lbrace\lambda\in\operatorname{spec}K:P_\lambda\delta_x\ne0\rbrace,\qquad v_x(K)=\text{number of elements of }\Lambda_x .
$$

The time $\tau$ is **resolving** if $\lambda\mapsto e^{-i\tau\lambda}$ takes different values on different elements of $\operatorname{spec}K$. It is *resolving at $x$* if this holds on $\Lambda_x$. All but countably many $\tau$ are resolving.

$\operatorname{Aut}(K)$ is the group of permutations $\sigma$ of the nodes with $K(\sigma x,\sigma y)=K(x,y)$ for all $x,y$. If it can move any node to any other, all nodes are *equivalent*.

**Standing assumption (S).** $N\ge2$, all $K(x,y)$ with $x\ne y$ are nonnegative, the net is connected, and all nodes are equivalent.

**Residues.** A family of $m$ integers is *complete modulo $m$* if every residue class modulo $m$ contains exactly one of them. For a nonzero integer $a$ let $v_2(a)$ be the largest $k$ such that $2^k$ divides $a$.

**The group $\mathbb F_2^r$.** Its elements are strings of $r$ binary digits, added without carrying. For $\xi,t\in\mathbb F_2^r$ let $\xi\cdot t=\sum_i\xi_it_i$ modulo 2. For a real function $w$ on $\mathbb F_2^r$ put $\hat w(\xi)=\sum_tw(t)(-1)^{\xi\cdot t}$.

## 3. Results

**Theorem 1 (criterion).** Let $\mu_1,\dots,\mu_m$ be the different occupied eigenvalues of $U$ at $v$, with weights $q_1,\dots,q_m$. The following are equivalent.

1. $v$ has a deadline.
2. $q_j=\frac1m$ for all $j$, and $\mu_1,\dots,\mu_m$ are all the $m$-th roots of one number $z$ with $\lvert z\rvert=1$.
3. $v,Uv,\dots,U^{m-1}v$ are orthonormal and $U^mv=zv$ with $\lvert z\rvert=1$.

In this case the deadline is $m$. Moreover $s_k=1$ for $k\lt m$, so the first "yes" comes at tick $m$ with probability 1. In every case $m=\dim\operatorname{span}\lbrace U^nv:n\ge0\rbrace$.

The mathematical content of Theorem 1 is known (Section 11). For the rotation in Section 38.6 the two eigenvalues are $e^{\pm i\varepsilon}$, each with weight $\frac12$. They are the two square roots of one number exactly when $e^{i\varepsilon}=-e^{-i\varepsilon}$, that is, for $\varepsilon\in\frac\pi2+\pi\mathbb Z$. So there is no deadline for $0\lt\varepsilon\lt\frac\pi2$, in agreement with the book, and at $\varepsilon=\frac\pi2$ the deadline is 2.

**Theorem 2 (one node of any net).** Let $K$ be a real symmetric matrix, $x$ a node and $m=v_x(K)$.

(a) Let $\tau$ be resolving at $x$. Then $\delta_x$ has a deadline if and only if $\lVert P_\lambda\delta_x\rVert^2=\frac1m$ for all $\lambda\in\Lambda_x$ and

$$
\lambda=\alpha+\frac{2\pi}{m\tau}\,n_\lambda\qquad(\lambda\in\Lambda_x)
$$

with a real number $\alpha$ and integers $n_\lambda$ that are complete modulo $m$. The deadline is then $m$.

(b) Some $\tau$ that is resolving at $x$ gives $\delta_x$ a deadline if and only if $\lVert P_\lambda\delta_x\rVert^2=\frac1m$ for all $\lambda\in\Lambda_x$ and $\lambda=\alpha+\beta n_\lambda$ with real $\alpha$, $\beta\gt0$ and integers $n_\lambda$ that are complete modulo $m$. Then $\tau=2\pi/(m\beta)$ is such a time.

(c) Suppose (b) holds and $m\ge2$. Then the differences of the elements of $\Lambda_x$ generate a group $\beta^\ast\mathbb Z$ with $\beta^\ast\gt0$. The times that are resolving at $x$ and give a deadline are exactly $2\pi p/(m\beta^\ast)$ with integers $p\ge1$ prime to $m$.

(d) Suppose that $K$ is connected and $K(y,z)\ge0$ for $y\ne z$. Let $\varphi$ be its positive unit eigenvector for the largest eigenvalue. If a $\tau$ that is resolving at $x$ gives $\delta_x$ a deadline, then $\varphi(x)^2=1/v_x(K)$.

In (a) the ladder must have the step that belongs to $\tau$. Take the net with 2 nodes and $K(x,y)=\frac12$ for all $x,y$. Its eigenvalues are 0 and 1, each with weight $\frac12$. Its deadline is 2 at $\tau=\pi$. At $\tau=1$, which is also resolving, it has none, because $1$ and $e^{-i}$ are not opposite numbers.

**Theorem 3 (mean time of return).** For every unitary $U$ and unit vector $v$ the return is certain in the long run, $\sum_{n\ge1}p_n=1$, and its mean time is $\sum_{n\ge1}np_n=m$, the number of occupied eigenvalues. If all nodes of the net $K$ are equivalent, the mean time for $\delta_x$ is the number of different values $e^{-i\tau\lambda}$, $\lambda\in\operatorname{spec}K$. It is at most $v(K)$, with equality if and only if $\tau$ is resolving.

The second half needs neither connectedness nor a sign condition. For a resolving $\tau$ the mean time of return therefore equals the number of dimensions that the node sees.

**Theorem 4 (nets with equivalent nodes).** Assume (S).

(a) Let $\tau\gt0$ be arbitrary. If $\delta_x$ has the deadline $d$, then $d$ divides $N$. Moreover $d=N$ if and only if $\tau$ is resolving, and also if and only if $d=v(K)$.

(b) The following are equivalent.

- (i) Some resolving $\tau$ gives $\delta_x$ a deadline.
- (ii) $N=2^r$, the nodes can be labelled by $\mathbb F_2^r$ such that $K(x,y)=w(x+y)$, and

$$
\hat w(\xi)=\alpha+\beta n_\xi\qquad(\xi\in\mathbb F_2^r)
$$

with real $\alpha$, $\beta\gt0$ and integers $n_\xi$ that are complete modulo $N$.

(c) If (ii) holds, then $\operatorname{Aut}(K)$ consists exactly of the $N$ translations $x\mapsto x+t$. The resolving times with a deadline are exactly $2\pi p/(N\beta^\ast)$ with odd $p\ge1$, where the differences of the eigenvalues generate $\beta^\ast\mathbb Z$. The time $2\pi/(N\beta)$ is one of them. For each of these times $s_k=1$ for $k\lt N$, $s_N=0$, and the states $U^k\delta_x$ with $0\le k\lt N$ are an orthonormal basis of $\mathbb C^N$.

So a net with a deadline at a resolving time shows its node all $N$ dimensions, one new dimension per tick. The converse fails, as the square with the weights 1 and 3 shows.

**Theorem 5 (weights on a basis).** Let $K(x,y)=w(x+y)$ on $\mathbb F_2^r$ with $r\ge1$, and let $\lbrace t\ne0:w(t)\ne0\rbrace$ be a basis $b_1,\dots,b_r$. Put $w_i=w(b_i)$. These numbers may have any sign, and $w(0)$ is arbitrary. The condition on $\hat w$ in Theorem 4(b)(ii) holds if and only if, after a change of the order,

$$
w_i=\gamma\,2^{i-1}m_i\qquad(i=1,\dots,r)
$$

with a real number $\gamma\gt0$ and odd integers $m_i$. Equivalently, there is a $\beta\gt0$ for which the numbers $a_i=2w_i/\beta$ are integers and $v_2(a_1),\dots,v_2(a_r)$ are $0,1,\dots,r-1$ in some order. Every $\beta$ that is possible in (ii) has this property, and every $\beta$ with this property is possible in (ii).

Theorem 4 applies to these nets for all signs. Let $\chi$ be the character of $\mathbb F_2^r$ with $\chi(b_i)=1$ if $w_i\gt0$ and $\chi(b_i)=-1$ if $w_i\lt0$. The diagonal matrix with the entries $\chi(x)$ turns $K$ into the net with the weights $\lvert w_i\rvert$ and maps $\delta_x$ to $\pm\delta_x$. So both nets have the same spectrum and the same deadlines.

On the square with the weights $a$ and $b$ the eigenvalues are $\pm a\pm b$. The weights $1,2$ give $3,1,-1,-3$ and the deadline 4 at $\tau=\frac\pi4$. The weights $1,3$ and $1,4$ have the valuations $0,0$ and $0,2$. Their eigenvalues $4,2,-2,-4$ and $5,3,-3,-5$ are all different, but there is no deadline at any resolving time.

**Theorem 6 (the doubling clock).** Let $w(0)=0$, $w(e_i)=2^{i-1}$ for the standard basis $e_1,\dots,e_r$ of $\mathbb F_2^r$ and $w=0$ elsewhere. Let $N=2^r$ and $\tau=\frac\pi N$. Then for every integer $k\ge0$

$$
U^k\delta_0=\bigotimes_{i=1}^r\Bigl(\cos\frac{\pi2^{i-1}k}N\,\lvert0\rangle-i\sin\frac{\pi2^{i-1}k}N\,\lvert1\rangle\Bigr),
$$

$U^N\delta_0=-\delta_0$, and the deadline is $N$. At tick $N/2$ the state is $\delta_{e_1}$ up to a factor of absolute value 1.

Halfway through the period the signal is certain to be at the neighbour across the weakest bond.

**Proposition 7 (no hypothesis can be dropped).**

(a) *Resolving.* The cube with the weights $1,1,1$ has 4 eigenvalues and $N=8$. At $\tau=\frac\pi2$ its deadline is 2. The net on $\mathbb Z/6$ with weight $\frac13$ at distance 1 and $\frac56$ at distance 3 has 4 eigenvalues. At $\tau=\frac{2\pi}3$ its deadline is 3. Neither time is resolving.

(b) *Connected.* Two separate edges of weight 1 have $N=4$. At the resolving time $\frac\pi2$ the deadline is 2.

(c) *Nonnegative.* The net on $\mathbb Z/6$ with weight $1$ at distance 1 and $-2$ at distance 3 is connected with equivalent nodes. At the resolving time $\frac{2\pi}9$ the deadline is 3.

(d) *Equivalent nodes.* The middle node of the path $a-b-c$ with weights 1 has the deadline 2 at the resolving time $\pi/(2\sqrt2)$, with $N=3$.

(e) Condition (ii) of Theorem 4 does not force the weights to sit on a basis. On $\mathbb F_2^2$ the weights $1,2,4$ at $01,10,11$ give the eigenvalues $7,1,-3,-5$ and the deadline 4 at $\tau=\frac\pi4$.

**Proposition 8 (the net of 13 jewels).** Let $A$ be the adjacency matrix of the icosahedron, $p$ a real polynomial, $b\ne0$ and $\gamma$ real, and

$$
K=\begin{pmatrix}p(A)&b\mathbf 1\\b\mathbf 1^{\mathsf T}&\gamma\end{pmatrix},\qquad M=\begin{pmatrix}p(5)&\sqrt{12}\,b\\\sqrt{12}\,b&\gamma\end{pmatrix}.
$$

The last row belongs to the centre. Let $\lambda_+\gt\lambda_-$ be the eigenvalues of $M$, and let $\tau\gt0$ be arbitrary.

(a) An outer jewel has a deadline if and only if the numbers $\tau(p(\sqrt5)-p(-\sqrt5))$, $\tau(\lambda_+-\lambda_-)$ and $\tau(\lambda_+-p(-1))$ lie in $2\pi\mathbb Z$ and $\tau(p(\sqrt5)-p(-1))$ lies in $\pi\mathbb Z$. The deadline is 1 if the last number is in $2\pi\mathbb Z$, and 2 otherwise. A deadline implies that $\tau(p(5)+\gamma-2p(-1))$ lies in $2\pi\mathbb Z$.

(b) The centre has a deadline in two cases only. It is 1 if $\tau(\lambda_+-\lambda_-)\in2\pi\mathbb Z$. It is 2 if $p(5)=\gamma$ and $\tau(\lambda_+-\lambda_-)\in\pi+2\pi\mathbb Z$.

(c) Give the 30 edges of the icosahedron the weight 1 and the 12 bonds to the centre the weight $c\gt0$. Let $A_c$ be the weighted adjacency matrix and $D$ the diagonal matrix of its row sums. Let $0\lt\varepsilon\le1$, and let $K$ be one of the matrices

$$
(1-\varepsilon)I+\varepsilon D^{-1/2}A_cD^{-1/2}\quad\text{(walk)},\qquad(1-\varepsilon)I+\varepsilon A_c\quad\text{(adjacency)}.
$$

Then no outer jewel has a deadline, for any $\tau\gt0$. The centre has one if and only if $\tau(\lambda_+-\lambda_-)\in2\pi\mathbb Z$, and then it is 1. Here

$$
\lambda_+-\lambda_-=\varepsilon\,\frac{5+2c}{5+c}\quad\text{(walk)},\qquad\lambda_+-\lambda_-=\varepsilon\sqrt{25+48c^2}\quad\text{(adjacency)}.
$$

Section 38.5 mixes by a random walk that keeps a share $1-\varepsilon$ in place. Its matrix $(1-\varepsilon)I+\varepsilon D^{-1}A_c$ is not symmetric, so $e^{-i\tau K}$ would not be unitary. The walk matrix in (c) is the symmetric matrix obtained from it by rescaling the coordinates with the square roots of the row sums. So in the net of the book no jewel has a deadline later than the first tick. At the first tick only the centre can have one, at the full revival of its two eigenvalues.

## 4. Proof of Theorem 1

**Lemma 9 (conservation).** $Uw_n=w_{n+1}+a_nv$ with $w_{n+1}\perp v$, and $s_n=s_{n+1}+p_{n+1}$. Hence $\sum_{n\lt h}p_{n+1}+s_h=1$ for all $h\ge0$, and $s_n$ does not increase.

*Proof.* $w_{n+1}=Uw_n-\langle v,Uw_n\rangle v$ is orthogonal to $v$. By Pythagoras $\lVert w_n\rVert^2=\lVert Uw_n\rVert^2=\lVert w_{n+1}\rVert^2+\lvert a_n\rvert^2$. The rest follows by summation from $s_0=1$. ∎

**Lemma 10 (closed cycle).** If $s_h=0$ for some $h$, then there are $D\ge1$ and $z$ with $\lvert z\rvert=1$ such that $v,Uv,\dots,U^{D-1}v$ are orthonormal and $U^Dv=zv$. Conversely, if this holds for some $D$ and $z$, then $s_n=1$ for $n\lt D$, $s_n=0$ for $n\ge D$, and $D=\dim\operatorname{span}\lbrace U^nv:n\ge0\rbrace$.

*Proof.* Let $s_h=0$. Then $w_n=0$ and $a_n=0$ for all $n\ge h$. By Lemma 9 and because $U$ is unitary,

$$
\langle w_i,w_j\rangle=\langle Uw_i,Uw_j\rangle=\langle w_{i+1},w_{j+1}\rangle+\overline{a_i}\,a_j .
$$

Let $l\ge1$, put $j=i+l$ and add these equations for $0\le i\lt h$. The sum telescopes to $\langle w_0,w_l\rangle-\langle w_h,w_{h+l}\rangle=\sum_{i\lt h}\overline{a_i}a_{i+l}$. The left side is 0, because $w_0=v\perp w_l$ and $w_h=0$. So $\sum_{i\ge0}\overline{a_i}a_{i+l}=0$ for every $l\ge1$.

By Lemma 9 $\sum_i\lvert a_i\rvert^2=1$, so some $a_i$ is not 0. Let $f$ be the first and $g$ the last index with $a_i\ne0$. If $f\lt g$, take $l=g-f$. A term with $i\lt f$ vanishes because $a_i=0$, and a term with $i\gt f$ vanishes because $i+l\gt g$. What remains is $\overline{a_f}a_g=0$, a contradiction. So $f=g$ and $\lvert a_f\rvert=1$.

Put $D=f+1$ and $z=a_f$. For $n\lt f$ we have $a_n=0$ and so $w_{n+1}=Uw_n$. Hence $w_n=U^nv$ for $n\le f$ and $s_f=1$. Then $s_{f+1}=s_f-\lvert a_f\rvert^2=0$, so $w_{f+1}=0$ and $U^Dv=Uw_f=a_fv=zv$. For $0\le j\lt k\le D-1$ we get $\langle U^jv,U^kv\rangle=\langle v,U^{k-j}v\rangle=\langle v,w_{k-j}\rangle=0$.

Conversely, let $v,\dots,U^{D-1}v$ be orthonormal and $U^Dv=zv$. By induction $w_n=U^nv$ for $n\lt D$, because $\langle v,U^{n+1}v\rangle=0$ for $n+1\lt D$. So $s_n=1$ for $n\lt D$, and $w_D=U^Dv-\langle v,U^Dv\rangle v=zv-zv=0$. The span of $v,\dots,U^{D-1}v$ has dimension $D$, contains $v$ and is mapped into itself by $U$. So it contains all $U^nv$. ∎

*Proof of Theorem 1.* Write $v_j=\Pi_{\mu_j}v$. Then $v=\sum_jv_j$ and $U^nv=\sum_j\mu_j^nv_j$. The vectors $v_j$ are orthogonal and not 0. The matrix $(\mu_j^n)$ with $0\le n\lt m$ is an invertible Vandermonde matrix, so every $v_j$ is a combination of $v,\dots,U^{m-1}v$. Hence $\operatorname{span}\lbrace U^nv:n\ge0\rbrace$ is spanned by the $v_j$ and has dimension $m$. Moreover

$$
\langle v,U^nv\rangle=\sum_jq_j\mu_j^n. \tag{1}
$$

*1 implies 3.* This is Lemma 10, where $D=m$ by the statement on the dimension.

*3 implies 2.* Comparing the components of $U^mv=zv$ gives $\mu_j^m=z$ for all $j$. The $m$ numbers $\mu_j$ are different, so they are all the $m$-th roots of $z$. By (1), orthonormality says $\sum_jq_j\mu_j^n=0$ for $0\lt n\lt m$ and $\sum_jq_j=1$. The Vandermonde matrix is invertible, so these $m$ equations have only one solution. The numbers $q_j=\frac1m$ are a solution. Indeed the $\mu_j$ are the numbers $\mu_1\omega^k$ with $\omega=e^{2\pi i/m}$ and $0\le k\lt m$, and $\sum_k\omega^{kn}=0$ for $0\lt n\lt m$.

*2 implies 1.* The same sum and (1) give $\langle v,U^nv\rangle=0$ for $0\lt n\lt m$, so $v,\dots,U^{m-1}v$ are orthonormal. Also $U^mv=\sum_j\mu_j^mv_j=zv$. Lemma 10 gives $s_m=0$ and $s_k=1$ for $k\lt m$. ∎

## 5. Proof of Theorem 2

The eigenspace of $U=e^{-i\tau K}$ for the number $\zeta$ is the sum of the $\lambda$-eigenspaces of $K$ with $e^{-i\tau\lambda}=\zeta$. So the occupied eigenvalues of $U$ at $\delta_x$ are the numbers $e^{-i\tau\lambda}$ with $\lambda\in\Lambda_x$, and the weight of $\zeta$ is

$$
\sum_{\lambda\in\Lambda_x,\ e^{-i\tau\lambda}=\zeta}\lVert P_\lambda\delta_x\rVert^2 . \tag{2}
$$

**(a)** If $\tau$ is resolving at $x$, there are $m=v_x(K)$ occupied eigenvalues with the weights $\lVert P_\lambda\delta_x\rVert^2$. By Theorem 1 a deadline exists if and only if the weights are $\frac1m$ and the numbers $e^{-i\tau\lambda}$ are all the $m$-th roots of one number $z=e^{-i\theta}$.

Suppose this holds. Then $m\tau\lambda-\theta\in2\pi\mathbb Z$, so $\lambda=\frac\theta{m\tau}+\frac{2\pi}{m\tau}n_\lambda$ with integers $n_\lambda$. The $m$ numbers $e^{-i\tau\lambda}$ are different, so the $n_\lambda$ are different modulo $m$ and hence complete. Conversely, if $\lambda=\alpha+\frac{2\pi}{m\tau}n_\lambda$ with complete $n_\lambda$, then $e^{-i\tau\lambda}=e^{-i\tau\alpha}e^{-2\pi in_\lambda/m}$ runs through all the $m$-th roots of $e^{-im\tau\alpha}$.

**(b)** The conditions are necessary by (a), with $\beta=\frac{2\pi}{m\tau}$. If they hold, put $\tau=\frac{2\pi}{m\beta}$. The numbers $e^{-i\tau\lambda}=e^{-i\tau\alpha}e^{-2\pi in_\lambda/m}$ are different, so $\tau$ is resolving at $x$, and (a) applies.

**(c)** Let $\tau$ be resolving at $x$ with a deadline. By (a) all differences of elements of $\Lambda_x$ lie in $\frac{2\pi}{m\tau}\mathbb Z$. Since $m\ge2$ they are not all 0. They generate a nonzero subgroup, so $\beta^\ast=\frac{2\pi}{m\tau}p$ with an integer $p\ge1$, and $\tau=\frac{2\pi p}{m\beta^\ast}$. Fix $\lambda_0\in\Lambda_x$ and write $\lambda=\lambda_0+\beta^\ast k_\lambda$ with integers $k_\lambda$. Then $n_\lambda-n_{\lambda_0}=pk_\lambda$. These numbers are complete modulo $m$. If a prime divided both $p$ and $m$, it would divide all of them, and the class of 1 would be missing. So $p$ is prime to $m$, and the $k_\lambda$ are complete modulo $m$ as well.

Conversely, let $p\ge1$ be prime to $m$ and $\tau=\frac{2\pi p}{m\beta^\ast}$. By (b) some time as in the previous paragraph exists, so the weights are $\frac1m$ and the $k_\lambda$ are complete. Hence the $pk_\lambda$ are complete, and $e^{-i\tau\lambda}=e^{-i\tau\lambda_0}e^{-2\pi ipk_\lambda/m}$ runs through all the $m$-th roots of one number. So $\tau$ is resolving at $x$ and gives a deadline.

**(d)** By Lemma 11(b) below the largest eigenvalue is simple with an eigenvector $\varphi$ without zeros. Its weight at $x$ is $\varphi(x)^2\ne0$, so (a) gives $\varphi(x)^2=\frac1m$. ∎

If $m=1$ in Theorem 2, then $\delta_x$ is an eigenvector of $K$, and the deadline is 1 for every $\tau$.

## 6. Proof of Theorem 3

Let $C=\operatorname{span}\lbrace U^nv:n\ge0\rbrace$. By Section 4 $\dim C=m$. $U$ maps $C$ into itself, and since $U$ is injective and $C$ has finite dimension, $UC=C$ and $U^\ast C=C$. Also $PC\subseteq C$. So $T=(I-P)U$ restricts to an operator $B$ on $C$ with $w_n=B^nv$, $B^\ast=U^\ast(I-P)\vert_C$ and

$$
BB^\ast=(I-P)UU^\ast(I-P)\vert_C=I_C-P\vert_C .
$$

*All eigenvalues of $B$ have absolute value less than 1.* Clearly $\lVert B\rVert\le1$. Suppose $By=\lambda y$ with $0\ne y\in C$ and $\lvert\lambda\rvert=1$. From $\lVert Uy\rVert^2=\lVert By\rVert^2+\lvert\langle v,Uy\rangle\rvert^2$ and $\lVert Uy\rVert=\lVert By\rVert$ we get $\langle v,Uy\rangle=0$. So $Uy=By=\lambda y$ and $\langle v,y\rangle=\bar\lambda\langle v,Uy\rangle=0$. Then $\langle U^nv,y\rangle=\langle v,U^{-n}y\rangle=\bar\lambda^n\langle v,y\rangle=0$ for all $n\ge0$, so $y\perp C$. This contradicts $0\ne y\in C$.

Hence $\lVert B^n\rVert\le c_0q^n$ for some $c_0$ and $q\lt1$, and $s_n\to0$ at a geometric rate. By Lemma 9 $\sum_np_n=1$. For the mean time use $P\vert_C=I_C-BB^\ast$:

$$
\sum_{n\lt h}s_n=\sum_{n\lt h}\operatorname{tr}(B^nPB^{\ast n})=\sum_{n\lt h}\bigl(\operatorname{tr}B^nB^{\ast n}-\operatorname{tr}B^{n+1}B^{\ast(n+1)}\bigr)=\dim C-\operatorname{tr}B^hB^{\ast h}\longrightarrow\dim C=m .
$$

Finally $\sum_{n=1}^hnp_n=\sum_{n=1}^hn(s_{n-1}-s_n)=\sum_{n\lt h}s_n-hs_h$, and $hs_h\to0$.

Now let all nodes of $K$ be equivalent. By Lemma 11(a) below $\Lambda_x=\operatorname{spec}K$. By Section 5 the number of occupied eigenvalues of $e^{-i\tau K}$ is the number of different values $e^{-i\tau\lambda}$ with $\lambda\in\operatorname{spec}K$. It is $v(K)$ exactly if $\tau$ is resolving. ∎

## 7. Proof of Theorem 4

**Lemma 11.** (a) If all nodes of $K$ are equivalent, then $\lVert P_\lambda\delta_x\rVert^2=m_\lambda/N$ for every eigenvalue $\lambda$ and every node $x$, where $m_\lambda$ is the multiplicity of $\lambda$. In particular $\Lambda_x=\operatorname{spec}K$.

(b) If $K$ is connected and $K(x,y)\ge0$ for $x\ne y$, then the largest eigenvalue of $K$ is simple, and its eigenvector can be chosen positive at every node.

*Proof.* (a) $P_\lambda$ is a polynomial in $K$ by Lagrange interpolation. So it commutes with the permutation matrices of the automorphisms, and $P_\lambda(\sigma x,\sigma x)=P_\lambda(x,x)$. The diagonal of $P_\lambda$ is constant with sum $\operatorname{tr}P_\lambda=m_\lambda$. Finally $\lVert P_\lambda\delta_x\rVert^2=P_\lambda(x,x)$.

(b) This is the theorem of Perron and Frobenius for symmetric matrices. Let $\lambda$ be the largest eigenvalue and $u$ a real unit eigenvector. For $x\ne y$ we have $K(x,y)\lvert u(x)\rvert\lvert u(y)\rvert\ge K(x,y)u(x)u(y)$, so $\langle\lvert u\rvert,K\lvert u\rvert\rangle\ge\langle u,Ku\rangle=\lambda$. A unit vector at which the quadratic form of $K$ reaches its maximum $\lambda$ is a $\lambda$-eigenvector, as one sees from an expansion in eigenvectors. So $K\lvert u\rvert=\lambda\lvert u\rvert$. If $\lvert u\rvert(x)=0$, then $0=\sum_{y\ne x}K(x,y)\lvert u\rvert(y)$ has only nonnegative terms, so $\lvert u\rvert$ vanishes at all neighbours of $x$. The net is connected, so $u=0$, a contradiction. Hence no real $\lambda$-eigenvector has a zero. If $u_1,u_2$ were independent real $\lambda$-eigenvectors, then $u_2(x)u_1-u_1(x)u_2$ would be a $\lambda$-eigenvector with a zero at $x$. So $\lambda$ is simple. ∎

**Lemma 12 (simple spectrum).** Let all nodes of $K$ be equivalent and all eigenvalues of $K$ simple. Then $G=\operatorname{Aut}(K)$ is isomorphic to $\mathbb F_2^r$ and only its neutral element fixes a node. So $N=\lvert G\rvert=2^r$. The nodes can be labelled by $\mathbb F_2^r$ such that $K(x,y)=w(x+y)$. The eigenvalues are the $N$ different numbers $\hat w(\xi)$.

*Proof.* The permutation matrix of $\sigma\in G$ commutes with $K$ and is orthogonal. So it maps each real eigenvector $u_\lambda$ to $\pm u_\lambda$. In the basis of the $u_\lambda$ all elements of $G$ are diagonal with entries $\pm1$. So they commute, and $\sigma^2=1$. A finite group with this property is a vector space over $\mathbb F_2$. If $\sigma$ fixes the node $x_0$, then $\sigma\rho x_0=\rho\sigma x_0=\rho x_0$ for all $\rho\in G$. Every node is of the form $\rho x_0$, so $\sigma=1$. Hence $\lvert G\rvert=N$.

Give the node $gx_0$ the label $g$ and write the group additively. Put $w(t)=K(tx_0,x_0)$. Applying the automorphism $h=h^{-1}$ gives $K(gx_0,hx_0)=K(hgx_0,x_0)=w(g+h)$. For $\xi\in\mathbb F_2^r$ let $\chi_\xi(y)=(-1)^{\xi\cdot y}$. Then $\sum_yw(x+y)\chi_\xi(y)=\sum_tw(t)\chi_\xi(x+t)=\hat w(\xi)\chi_\xi(x)$. The $N$ functions $\chi_\xi$ are orthogonal, so they are a basis of eigenvectors, and the eigenvalues of $K$ are the $\hat w(\xi)$. They are simple, so these numbers are different. ∎

*Proof of Theorem 4.* **(a)** Let $\delta_x$ have the deadline $d$. By Theorem 1 there are $d$ occupied eigenvalues of $U$, each with weight $\frac1d$. By (2) and Lemma 11(a) such a weight is $\frac1N$ times the sum of the multiplicities of the eigenvalues $\lambda$ that belong to it. So $N/d$ is an integer.

If $d=N$, each of these sums of multiplicities is 1. So each occupied eigenvalue of $U$ belongs to one $\lambda$, and $\tau$ is resolving. If $\tau$ is resolving, every sum has only one term, so $m_\lambda=N/d$ for all $\lambda$. By Lemma 11(b) one of the multiplicities is 1. So $d=N$. Finally $d$ is the number of different values $e^{-i\tau\lambda}$, and this is $v(K)$ exactly if $\tau$ is resolving.

**(b)** *(i) implies (ii).* By (a) $v(K)=d=N$, so all eigenvalues are simple. Lemma 12 gives $N=2^r$, the labels and $\operatorname{spec}K=\lbrace\hat w(\xi)\rbrace$. Theorem 2(b) with $m=N$ gives the ladder.

*(ii) implies (i).* The $n_\xi$ are different, so the $N$ eigenvalues $\hat w(\xi)$ are different and simple. By Lemma 11(a) every weight is $\frac1N$. Theorem 2(b) with $m=N$ says that $\tau=2\pi/(N\beta)$ is resolving and gives a deadline.

**(c)** Under (ii) all eigenvalues are simple. By Lemma 12 $\operatorname{Aut}(K)$ has $N$ elements. The $N$ translations preserve $K$, because $w((x+t)+(y+t))=w(x+y)$. So they are all automorphisms. The set of times is Theorem 2(c) with $m=N=2^r\ge2$, where "prime to $m$" means "odd". For these times Theorem 1 gives the values of $s_k$ and $N$ orthonormal vectors in $\mathbb C^N$. ∎

## 8. Proofs of Theorems 5 and 6

**Lemma 13 (subset sums).** Let $a_1,\dots,a_r$ be nonzero integers and $\sigma_S=\sum_{i\in S}a_i$ for $S\subseteq\lbrace1,\dots,r\rbrace$. The $2^r$ numbers $\sigma_S$ are complete modulo $2^r$ if and only if $v_2(a_1),\dots,v_2(a_r)$ are $0,1,\dots,r-1$ in some order.

*Proof.* Let $N=2^r$ and $\zeta=e^{2\pi i/N}$, and let $c(k)$ be the number of sets $S$ with $\sigma_S\equiv k$ modulo $N$. Then $\sum_kc(k)=N$. The $\sigma_S$ are complete if and only if $c$ is constant. A function on $\mathbb Z/N$ is constant if and only if its Fourier coefficients at all $j\not\equiv0$ vanish. These coefficients are

$$
\sum_kc(k)\zeta^{jk}=\sum_S\zeta^{j\sigma_S}=\prod_{i=1}^r\bigl(1+\zeta^{ja_i}\bigr).
$$

Let $0\lt j\lt N$ and $k=r-v_2(j)$. Then $\omega=\zeta^j$ is a primitive $2^k$-th root of unity, and every $k$ from 1 to $r$ occurs. The product is 0 if and only if $\omega^{a_i}=-1$ for some $i$. The equation $\omega^a=-1$ means $\omega^{2a}=1$ and $\omega^a\ne1$, that is, $2^k$ divides $2a$ but not $a$. This is $v_2(a)=k-1$. So the sums are complete if and only if each of the $r$ values $0,\dots,r-1$ is taken by some $v_2(a_i)$. There are only $r$ indices, so each value is then taken once. ∎

*Proof of Theorem 5.* The map $\xi\mapsto(\xi\cdot b_1,\dots,\xi\cdot b_r)$ is a bijection of $\mathbb F_2^r$, because the $b_i$ are a basis. So the numbers $\hat w(\xi)=w(0)+\sum_iw_i(-1)^{\xi\cdot b_i}$ are the numbers

$$
w(0)+W-2\sum_{i\in S}w_i,\qquad W=\sum_iw_i,\qquad S\subseteq\lbrace1,\dots,r\rbrace,
$$

each $S$ occurring once.

Let these numbers be $\alpha+\beta n_S$ with $\beta\gt0$ and complete $n_S$. Subtracting the case $S=\varnothing$ gives $\sum_{i\in S}a_i=n_\varnothing-n_S$ with $a_i=2w_i/\beta$. So the $a_i=n_\varnothing-n_{\lbrace i\rbrace}$ are integers. They are not 0, because $w_i\ne0$. The sums $n_\varnothing-n_S$ are complete, because the $n_S$ are. By Lemma 13 the $v_2(a_i)$ are $0,\dots,r-1$ in some order. After a change of the order $a_i=2^{i-1}m_i$ with odd $m_i$, and $w_i=\gamma2^{i-1}m_i$ with $\gamma=\frac\beta2$.

Conversely, let $\beta\gt0$ be such that the $a_i=2w_i/\beta$ are integers with $v_2(a_i)$ equal to $0,\dots,r-1$ in some order. Put $\alpha=w(0)+W$ and $n_S=-\sum_{i\in S}a_i$. By Lemma 13 the $n_S$ are complete modulo $2^r$, and the eigenvalues are $\alpha+\beta n_S$. If $w_i=\gamma2^{i-1}m_i$ with odd $m_i$, then $\beta=2\gamma$ is such a number, with $a_i=2^{i-1}m_i$. ∎

*Proof of Theorem 6.* Let $X_i$ be the matrix that changes the $i$-th digit of a label. Then $K=\sum_i2^{i-1}X_i$. The $X_i$ commute and $X_i^2=I$, so $e^{-i\theta X_i}=(\cos\theta)I-i(\sin\theta)X_i$ and

$$
U^k=\prod_{i=1}^r\Bigl(\cos\frac{\pi2^{i-1}k}N\,I-i\sin\frac{\pi2^{i-1}k}N\,X_i\Bigr).
$$

Applied to $\delta_0=\lvert0\rangle\otimes\dots\otimes\lvert0\rangle$ this is the product formula. The eigenvalues are $N-1-2\sum_i\xi_i2^{i-1}$. This is condition (ii) of Theorem 4 with $\alpha=N-1$, $\beta=2$ and $n_\xi=-\sum_i\xi_i2^{i-1}$, so $\tau=\frac\pi N=\frac{2\pi}{N\beta}$ gives the deadline $N$. For $k=N$ all sines vanish and the cosines are $\cos(\pi2^{i-1})$, which is $-1$ for $i=1$ and $1$ for $i\ge2$. So $U^N\delta_0=-\delta_0$. For $k=\frac N2$ the angles are $\frac\pi2,\pi,2\pi,4\pi,\dots$. The first factor is $-i\lvert1\rangle$ and the others are $\pm\lvert0\rangle$. ∎

The deadline can also be read off from the formula. For $0\lt k\lt N$ the amplitude at $0$ is $\prod_i\cos\frac{\pi2^{i-1}k}N$. The factor with $i=r-v_2(k)$ is the cosine of an odd multiple of $\frac\pi2$, so the product is 0.

## 9. Proof of Proposition 7

In each case the spectrum and Theorem 1 give the deadline. In (a), (b), (c) and (e) all nodes are equivalent, and the weight of an eigenvalue is its multiplicity divided by $N$ by Lemma 11(a).

(a) The cube has the eigenvalues $3,1,-1,-3$ with weights $\frac18,\frac38,\frac38,\frac18$. At $\tau=\frac\pi2$ the phases $e^{-i\tau\lambda}$ are $i,-i,i,-i$. The two different phases $\pm i$ have weight $\frac12$ each and are the square roots of $-1$. On $\mathbb Z/6$ the eigenvalues are $\frac23\cos\frac{\pi k}3+\frac56(-1)^k$ for $k=0,\dots,5$, that is, $\frac32,-\frac12,\frac12,-\frac32,\frac12,-\frac12$. At $\tau=\frac{2\pi}3$ both $\pm\frac32$ give $-1$, and $\pm\frac12$ give $e^{\mp i\pi/3}$. Each of the three phases has weight $\frac13$, and they are the cube roots of $-1$.

(b) The eigenvalues are $\pm1$, each with multiplicity 2. At $\tau=\frac\pi2$ the phases are $\mp i$.

(c) The eigenvalues are $2\cos\frac{\pi k}3-2(-1)^k$, that is, $0,3,-3,0,-3,3$. Each of $3,0,-3$ has weight $\frac13$. At $\tau=\frac{2\pi}9$ the phases are $e^{-2\pi i/3},1,e^{2\pi i/3}$. Lemma 11(b) fails here, because the largest eigenvalue has multiplicity 2.

(d) The eigenvalues are $\sqrt2,0,-\sqrt2$ with unit eigenvectors $\frac12(1,\sqrt2,1)$, $\frac1{\sqrt2}(1,0,-1)$ and $\frac12(1,-\sqrt2,1)$. The middle node has the weights $\frac12,0,\frac12$. At $\tau=\pi/(2\sqrt2)$ the phases of $\pm\sqrt2$ are $\mp i$. This agrees with Theorem 2(d), since $\varphi(b)^2=\frac12$ and $v_b(K)=2$.

(e) The eigenvalues are $7,1,-3,-5$. Written as $7-2n$ they have $n=0,3,5,6$, which are $0,3,1,2$ modulo 4. So (ii) holds with $\beta=2$, and $\tau=\frac{2\pi}{4\cdot2}=\frac\pi4$. ∎

## 10. Proof of Proposition 8

**The icosahedron.** Let $J$ be the matrix of the permutation that exchanges opposite vertices. Two adjacent vertices have 2 common neighbours, two vertices at distance 2 have 2, and opposite vertices have none. The vertices at distance 2 from $x$ are the neighbours of its opposite vertex. So the entry of $AJ$ at $(x,y)$ is 1 if $x$ and $y$ have distance 2, and 0 otherwise. This matrix is symmetric, hence $AJ=(AJ)^{\mathsf T}=JA$. Counting common neighbours gives

$$
A^2=5I+2A+2AJ .
$$

On the space where $J=1$ this is $A^2=5I+4A$, so the eigenvalues there can only be $5$ and $-1$. On the space where $J=-1$ it is $A^2=5I$, with the eigenvalues $\pm\sqrt5$. Both spaces have dimension 6. The trace of $A$ on each of them is 0, because $\operatorname{tr}A=\operatorname{tr}AJ=0$. So the multiplicities of $5,-1,\sqrt5,-\sqrt5$ are $1,5,3,3$. All vertices are equivalent, so by Lemma 11(a) their weights at a vertex are $\frac1{12},\frac5{12},\frac14,\frac14$. The eigenvector for 5 is $\mathbf 1$.

**The atoms.** Extend the eigenspaces $E_\mu$ of $A$ for $\mu=\sqrt5,-1,-\sqrt5$ by 0 at the centre. They are orthogonal to $\mathbf 1$, so $K$ acts on $E_\mu$ as the number $p(\mu)$. Let $u$ be the unit vector $\mathbf 1/\sqrt{12}$ on the 12 outer jewels and let $\delta_o$ be the signal at the centre. The plane spanned by $u$ and $\delta_o$ is mapped into itself, with the matrix $M$. Its eigenvalues differ, since $(\lambda_+-\lambda_-)^2=(p(5)-\gamma)^2+48b^2\gt0$. For some angle $\phi$ the vectors $f_+=(\cos\phi)u+(\sin\phi)\delta_o$ and $f_-=-(\sin\phi)u+(\cos\phi)\delta_o$ are unit eigenvectors for $\lambda_+$ and $\lambda_-$. Since $b\ne0$, neither $u$ nor $\delta_o$ is an eigenvector, so $\sin\phi\cos\phi\ne0$.

The signal at an outer jewel has five orthogonal parts, each in an eigenspace of $K$:

| Part in | $E_{\sqrt5}$ | $E_{-1}$ | $E_{-\sqrt5}$ | $\mathbb Rf_+$ | $\mathbb Rf_-$ |
| --- | --- | --- | --- | --- | --- |
| Squared length | $\frac14$ | $\frac5{12}$ | $\frac14$ | $\frac1{12}\cos^2\phi$ | $\frac1{12}\sin^2\phi$ |
| Eigenvalue of $K$ | $p(\sqrt5)$ | $p(-1)$ | $p(-\sqrt5)$ | $\lambda_+$ | $\lambda_-$ |

The signal at the centre has the parts $(\sin\phi)f_+$ and $(\cos\phi)f_-$. The weight of a phase of $U$ is the sum of the squared lengths of the parts with this phase. This remains true if some eigenvalues in the table coincide.

**(a)** By Theorem 1 a deadline $d$ means that the parts fall into $d$ classes of equal phase, each of weight $\frac1d$, and that the $d$ phases are the $d$-th roots of one number. The class of $E_{-1}$ has weight at least $\frac5{12}\gt\frac13$. So $d\le2$. For $d=1$ all five phases agree. Let $d=2$. The class of $E_{-1}$ needs exactly $\frac1{12}$ more. A part of weight $\frac14$ is too large, and each of $\frac1{12}\cos^2\phi$ and $\frac1{12}\sin^2\phi$ alone is too small. So the classes are $\lbrace E_{-1},f_+,f_-\rbrace$ and $\lbrace E_{\sqrt5},E_{-\sqrt5}\rbrace$, and their phases are opposite. In both cases the first three numbers in (a) are in $2\pi\mathbb Z$. The fourth is in $2\pi\mathbb Z$ for $d=1$ and in $\pi+2\pi\mathbb Z$ for $d=2$. Conversely, these conditions give the classes just described. For the last statement add $\tau(\lambda_+-p(-1))$ and $\tau(\lambda_--p(-1))$ and use $\lambda_++\lambda_-=p(5)+\gamma$.

**(b)** The centre has two parts of positive weight. Either their phases agree and the deadline is 1, or both weights are $\frac12$ and the phases are opposite. Equal weights mean $\cos^2\phi=\sin^2\phi$, so one of the vectors $(1,1)$ and $(1,-1)$ is an eigenvector of $M$, and hence $p(5)=\gamma$. Conversely, $p(5)=\gamma$ makes both of them eigenvectors.

**(c)** The row sums of $A_c$ are $5+c$ at an outer jewel and $12c$ at the centre. So both matrices have the form of the proposition with $\gamma=1-\varepsilon$ and

$$
p(t)=1-\varepsilon+\kappa t,\qquad\kappa=\frac\varepsilon{5+c},\quad b=\varepsilon\sqrt{\frac c{12(5+c)}}\quad\text{(walk)},\qquad\kappa=\varepsilon,\quad b=\varepsilon c\quad\text{(adjacency)}.
$$

Hence

$$
p(\sqrt5)-p(-\sqrt5)=2\sqrt5\,\kappa,\qquad p(5)+\gamma-2p(-1)=7\kappa,\qquad p(5)-\gamma=5\kappa .
$$

Suppose that an outer jewel has a deadline. By (a) $2\sqrt5\kappa\tau=2\pi k$ and $7\kappa\tau=2\pi l$ with integers $k$ and $l$. They are not 0, because $\kappa\tau\ne0$. So $\sqrt5=\frac{7k}{2l}$ would be rational, a contradiction.

For the centre $p(5)\ne\gamma$, so (b) leaves only the deadline 1. Finally $(\lambda_+-\lambda_-)^2=25\kappa^2+48b^2$. For the walk this is

$$
\frac{25\varepsilon^2}{(5+c)^2}+\frac{4\varepsilon^2c}{5+c}=\varepsilon^2\,\frac{25+20c+4c^2}{(5+c)^2}=\Bigl(\varepsilon\,\frac{5+2c}{5+c}\Bigr)^2,
$$

and for the adjacency matrix it is $\varepsilon^2(25+48c^2)$. ∎

Both exclusions in (c) depend on the numbers of this net, not on its shape alone. Take $p(t)=\frac14t^2$, $b=1$, $\gamma=\frac94$ and $\tau=\pi$. Then $p(\pm\sqrt5)=\frac54$, $p(-1)=\frac14$, and the eigenvalues of $M$ are $\frac{33}4$ and $\frac14$. By (a) every outer jewel has the deadline 2. In the adjacency model with $c=1$, $\varepsilon=1$ and an additional weight 5 at the centre itself, $p(5)=\gamma=5$ and $\lambda_+-\lambda_-=4\sqrt3$, and by (b) the centre has the deadline 2 at $\tau=\pi/(4\sqrt3)$.

## 11. Relation to earlier work

**Known before.**

- F. A. Grünbaum, L. Velázquez, A. H. Werner and R. F. Werner, *Recurrence for discrete time unitary evolutions*, Commun. Math. Phys. 320 (2013), 543–569, [doi:10.1007/s00220-012-1645-2](https://doi.org/10.1007/s00220-012-1645-2), [arXiv:1202.3903](https://arxiv.org/abs/1202.3903). Their Theorem 2 says that the mean time of return is the number of occupied eigenvalues. This is the first half of Theorem 3. Their Section 5 shows that the time of return has variance 0 exactly for $n$ equal point masses at the $n$-th roots of a number of absolute value 1, and calls this a "clock" unitary. Theorem 1 is this statement. It starts from the assumption $s_n=0$ for some $n$, which looks weaker than variance 0, and Lemma 10 shows that it is not.
- Lemma 9, the equivalence of 1 and 3 in Theorem 1 and the first half of Theorem 3 are also theorems checked by the Lean kernel, and Section 7.3 of the book cites them: [monitored_return_conservation](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/Golden/Frozen/state/D5/S3/QuantumChannels/ProjectionDiagnostics/MonitoredReturnConservation.lean.json), [survival_zero_iff_phased_cycle](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/Golden/Frozen/state/D5/S3/QuantumChannels/ProjectionDiagnostics/MonitoredFiniteDeadline.lean.json) and [monitored_spectral_mean](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/Golden/Frozen/state/D5/S3/QuantumChannels/ProjectionDiagnostics/MonitoredSpectralMean.lean.json). The proofs above do not rely on them. No other statement of this note has a machine-checked proof.
- H. Friedman, D. A. Kessler and E. Barkai, *Quantum walks: The first detected passage time problem*, Phys. Rev. E 95 (2017), 032141, [doi:10.1103/PhysRevE.95.032141](https://doi.org/10.1103/PhysRevE.95.032141), [arXiv:1611.05676](https://arxiv.org/abs/1611.05676). For rings of any length they state that the mean number of questions is the number of different phases $e^{-iE_k\tau}$ (equation 59), and that it drops at exceptional times at which $\tau$ times a difference of energies is a multiple of $2\pi$ (equation 58). The second half of Theorem 3 is the same statement for all nets with equivalent nodes.
- Lemma 12 is classical. That a graph with different eigenvalues has only automorphisms of order at most 2 goes back to A. Mowshowitz (*The group of a graph whose adjacency matrix has all distinct eigenvalues*, in F. Harary (ed.), Proof Techniques in Graph Theory, Academic Press, 1969, 109–110) and to M. Petersdorf and H. Sachs (*Spektrum und Automorphismengruppe eines Graphen*, Combinatorial Theory and its Applications III, North-Holland, 1970, 891–907). For transitive graphs see H. Sachs and M. Stiebitz (*Simple eigenvalues of transitive graphs*, Studia Sci. Math. Hungar. 17 (1982), 77–90). We know these three papers through later citations. The neighbouring note on visible dimensions discusses them.
- Lemma 13 has a close relative for the infinite group $\mathbb Z$. N. G. de Bruijn (*On bases for the set of integers*, Publ. Math. Debrecen 1 (1950), 232–242) proved a conjecture of Szele: if every integer is a sum of different elements of a set in exactly one way, then the set has the form $\lbrace d_1,2d_2,4d_3,\dots\rbrace$ with odd $d_i$. We know this paper through the survey of T. Kloks, *De combinatoriek van De Bruijn*, [arXiv:1208.1361](https://arxiv.org/abs/1208.1361), Theorem 7. Over $\mathbb Z$ the condition is necessary, but not sufficient. Modulo $2^r$ it is both.
- Systems that run through $N$ orthogonal states at equal times, with equally spaced energies of equal weight, are standard models of a quantum clock: A. Peres, *Measurement of time by quantum clocks*, Am. J. Phys. 48 (1980), 552–557, [doi:10.1119/1.12061](https://doi.org/10.1119/1.12061), and N. Margolus and L. B. Levitin, *The maximum speed of dynamical evolution*, Physica D 120 (1998), 188–195, [doi:10.1016/S0167-2789(98)00054-2](https://doi.org/10.1016/S0167-2789(98)00054-2).

**Related, but different.** Perfect state transfer asks whether an unmonitored walk is at another node at one time. For nets on $\mathbb F_2^r$ with weights 0 and 1 it is studied by A. Bernasconi, C. Godsil and S. Severini (*Quantum networks on cubelike graphs*, Phys. Rev. A 78 (2008), 052320, [arXiv:0808.0510](https://arxiv.org/abs/0808.0510)) and by W.-C. Cheung and C. Godsil (*Perfect state transfer in cubelike graphs*, Linear Algebra Appl. 435 (2011), 2468–2474, [arXiv:1010.4721](https://arxiv.org/abs/1010.4721)). A deadline at a resolving time asks more of the return, since every earlier state must be orthogonal to the start.

**No source found.** We found no source for Theorem 4, in particular for the divisibility $d\mid N$ and for the equivalence of a deadline at a resolving time with a complete ladder on $\mathbb F_2^r$, for the law in Theorem 5 as a statement about nets, or for Proposition 8. The search was short, and no priority is claimed. The ingredients of these proofs are elementary or classical.

**What remains open.** Theorem 5 describes the nets of Theorem 4(b) whose weights sit on a basis. A similar description for arbitrary supports is not given here. For nets whose nodes are not equivalent, Theorem 2 gives a condition on the spectrum at one node, but no list of nets.

## 12. Finite checks

The program [certain-return-deadlines-on-transitive-nets.py](certain-return-deadlines-on-transitive-nets.py) runs the protocol from its definition: apply $U$, delete the component along the start, test whether anything is left. Phases are roots of unity, and the arithmetic is exact in $\mathbb Q(\zeta)$. Zero is decided by divisibility by the cyclotomic polynomial. Nine of the 100 checks use floating point numbers instead, and their lines say so. Six concern mean times and three the net of 13 jewels.

"Every $\tau$" in the table is meant literally. By Theorem 1 a deadline $d$ forces the differences of the occupied eigenvalues into $\frac{2\pi}{d\tau}\mathbb Z$, and $d$ is at most their number. For integer eigenvalues whose differences have the greatest common divisor $g$, only the times $\frac{2\pi a}{dg}$ are left. All of them are tested.

| Statement | What is checked |
| --- | --- |
| Theorem 1 | 11651 choices of weights with small denominators on up to 8 roots of unity of order up to 12: the protocol closes exactly when condition 2 holds; the rotation of Section 38.6 at the angles $\pi a/q$ with $q\le24$; the example after Theorem 2 at $\tau=\frac{2\pi}3$ and $\tau=\pi$ |
| Theorem 2(c) | equal weights on $m\le6$ integers from $0$ up to $12$, every $\tau$ |
| Theorem 3 | weights equal to multiplicity divided by $N$ at every node of five nets, exact; mean times to 6 decimals in floating point |
| Theorem 4 | every $\tau$ for all connected nets with small integer weights on $\mathbb Z/2$, $(\mathbb Z/2)^2$, $(\mathbb Z/2)^3$, $\mathbb Z/3$, $\mathbb Z/4$, $\mathbb Z/6$, $\mathbb Z/2\times\mathbb Z/4$, $(\mathbb Z/3)^2$ and $\mathbb Z/2\times\mathbb Z/6$, and for the Petersen graph; automorphism groups of the 672 nets on $(\mathbb Z/2)^3$ with weights $0,1,2,4$ that satisfy (ii) |
| Lemma 13 | all multisets in the ranges printed by the program, $r\le6$ |
| Theorem 5 | all multisets of nonzero integer weights from $1$ to $8$ for $r\le4$ and from $-6$ to $6$ for $r=2,3$ |
| Theorem 6 | $N=2,4,\dots,64$: the product formula at every tick, exact |
| Proposition 7 | all examples in the coordinates of the nodes; the path in $\mathbb Q(\zeta_8)$, which contains $\sqrt2$ |
| Proposition 8 | the equation for $A^2$, the equivalence of the vertices, and for 8 values of $c$ and 4 values of $\varepsilon$ in both models the annihilating polynomial of $K$ and the first five moments at every node, which determine the table of parts when the eigenvalues in it differ; all 52 ways to group the five parts; the two examples at the end of Section 10; in floating point 100 runs of the full $13\times13$ matrix through tick 5 |

Among the 15984 connected nets on $(\mathbb Z/2)^3$ with weights $0,1,2,4$, exactly 672 satisfy (ii). In 168 of them the weights sit on a basis, namely 28 bases with $1,2,4$ in 6 orders. In the other 504 they do not. These counts come from the computation alone.

No proof above uses a computation. The checks cover finitely many nets, and all of these have rational eigenvalues, apart from the path, the icosahedron and the net of 13 jewels. They do not prove the theorems for all $N$, all weights or all $c$, and they do not test the statements about the literature. In the floating point runs a survival above $10^{-6}$ through tick 5 excludes a deadline at the tested $\tau$ by Lemma 10, because an outer jewel has at most five occupied eigenvalues. The irrationality argument in Section 10 covers all other $\tau$. The model assumes an ideal detector, exact weights and an exact time $\tau$. Nothing is claimed about a physical device or about the physical reading of the nets in the book.

## 13. Running the program

Run from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/certain-return-deadlines-on-transitive-nets.py
```

Python 3.9 or later is enough. Only the standard library is used, no files are read and no random numbers are drawn. Each check prints one line, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`. The last line is `100 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 the run takes 5 to 10 seconds of processor time.
