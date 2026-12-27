# Scalar intensities of the 64 gates without addresses

This note supports the three paragraphs of [section 38.18.3](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* that read a short closed transport through the numbers $\operatorname{Re}(u_lq\bar u_r)^2$ after the gate addresses have been erased. The results are written proofs. The program `scalar-intensities-without-addresses.py` checks the finite and numerical parts.

## 0. Setting

Let $q=(q_1,q_2,q_3,q_4)=(w,v)$ be a unit quaternion, $w=\cos(\Omega/2)$, $|v|=\sin(\Omega/2)$, where $\Omega$ is the rotation angle. Let $u_l,u_r$ run through the eight units $(1\pm i\pm j\pm k)/2$. The intensity of an address is $I=\operatorname{Re}(u_lq\bar u_r)^2=\langle q,\bar u_lu_r\rangle^2$. Up to sign, the 64 products $\bar u_lu_r$ are the four coordinate units, 8 times each, and the eight directions $(1,\pm1,\pm1,\pm1)/2$, 4 times each. After $d$ independent uniform steps the state is $gq\bar h$ and $I=\langle q,\bar gh\rangle^2$. The product $\bar gh$ consists of $2d$ independent one-sided steps, and its rotation has the law $\mu_\delta$ of [section 0 of the companion note](erased-gate-labels.md) with $\delta=4^{-d}$. So the coordinate directions share the weight $c=\frac{1+2\delta}3$ equally and the eight others share $1-c$ equally. For $d=1$ this is $c=\frac12$, the distribution over all 64 addresses.

Put $p_j=\sum_iq_i^{2j}$, so $p_1=1$, and $X=\sum_i\epsilon_iq_i$ with independent fair signs. The moments $m_j=\mathbb E I^j$ are

$$
m_j=\frac{c\,p_j}4+\frac{(1-c)\,\mathbb E X^{2j}}{4^j}.
$$

## 1. The four squares are determined at every depth

**Proposition 1.** For every $d\ge1$ the numbers $m_2,m_3,m_4$ determine the unordered list $q_1^2,\dots,q_4^2$. This list determines the whole distribution of $I$.

*Proof.* From $\mathbb Ee^{tX}=\prod_i\cosh(tq_i)$ and $p_1=1$,

$$
\mathbb EX^4=3-2p_2,\quad \mathbb EX^6=15-30p_2+16p_3,\quad
\mathbb EX^8=105-420p_2+140p_2^2+448p_3-272p_4 .
$$

In the equations for $m_2,m_3,m_4$ the coefficients of $p_2,p_3,p_4$ are therefore

$$
\frac c4-\frac{1-c}8=\frac\delta4,\qquad \frac c4+\frac{1-c}4=\frac14,\qquad \frac c4-\frac{17(1-c)}{16}=\frac{7\delta-5}8 .
$$

None is zero for $0<\delta\le\frac14$, so $p_2,p_3,p_4$ follow one after the other. Newton's identities give the polynomial with the roots $q_i^2$. Conversely, sign changes and permutations of the coordinates preserve both families of directions, up to sign, and their weights. $\square$

For $d=1$ the coefficients are $\frac1{16},\frac14,-\frac{13}{32}$.

**The angle.** If $0\le\Omega\le\pi/2$, then $w^2\ge\frac12$ is the largest square, so the 64 unlabelled intensities determine $\Omega$. This range is the largest one that starts at $0$. The quaternions $(\cos(\frac\pi4-\epsilon),\sin(\frac\pi4-\epsilon),0,0)$ and $(\sin(\frac\pi4-\epsilon),\cos(\frac\pi4-\epsilon),0,0)$ have the same list, with the angles $\frac\pi2\mp2\epsilon$.

## 2. The loss at depth $d$

**Proposition 2.** The intensity distributions of $(1,0,0,0)$ and $(1,1,1,1)/2$ have total variation $4^{-d}$, while their values of $p_2$ are $1$ and $\frac14$. If the distribution is known up to total variation $\eta$, then $p_2$ is known up to $4\eta/\delta$. So the worst amplification from total variation to $p_2$ is of the order $4^d$.

*Proof.* On the values $0,\frac14,1$ the two distributions are

$$
\Bigl(\tfrac{3c}4,\;1-c,\;\tfrac c4\Bigr),\qquad\Bigl(\tfrac{3(1-c)}8,\;\tfrac{1+c}2,\;\tfrac{1-c}8\Bigr).
$$

Since $c>\frac13$, the first is larger at $0$ and at $1$, and the total variation is $\frac{9c-3}8+\frac{3c-1}8=\frac{3c-1}2=\delta$. For the second claim, $0\le I^2\le1$ gives $|\Delta m_2|\le\eta$, and $\Delta m_2=\frac\delta4\Delta p_2$. $\square$

## 3. The sharp distance between two short angles

For one reading of each of the 64 addresses let $H(q)$ be the list of intensities in increasing order.

**Proposition 3.** Let $0\le\Omega,\Omega'\le2\arctan(1/\sqrt{11})$. Over all rotation axes of the two transports, the smallest value of $\|H(q)-H(q')\|_\infty$ is

$$
\Delta=\max\Bigl\lbrace\frac{|\cos\Omega-\cos\Omega'|}2,\frac{|\sin\Omega-\sin\Omega'|}4\Bigr\rbrace .
$$

If every intensity may have an independent error in $[-\eta,\eta]$ before the addresses are erased, the two angles can produce the same report exactly when $\eta\ge\Delta/2$.

*Proof.* By the Cauchy–Schwarz inequality with $(3,1,1)$, $\|v\|_1+2\|v\|_\infty\le\sqrt{11}\,|v|\le w$. So the squares $v_i^2$, 24 readings, are at most every reading $(w+\epsilon\cdot v)^2/4$, because $w-\|v\|_1\ge2\|v\|_\infty$. These 32 middle readings are at most $w^2$, which occurs 8 times. Since $w\ge\|v\|_1$, the middle readings increase with $x=\epsilon\cdot v$. Let $B_1\le\dots\le B_{32}$ be their ordered list. The values $x$ are symmetric, so $B_{33-j}-B_j$ comes from a pair $x,-x$ and equals $w|x|$ for $j\le16$. As $\mathbb E(\epsilon\cdot v)^2=|v|^2$, the root mean square of $B_j-B_{33-j}$ over all $j$ is $w|v|=\frac12\sin\Omega$.

Let $\|H(q)-H(q')\|_\infty=r$. The last entries give $r\ge|w^2-w'^2|=\frac12|\cos\Omega-\cos\Omega'|$. The differences $B_j-B_{33-j}$ change by at most $2r$, and so does their root mean square. Hence $\frac12|\sin\Omega-\sin\Omega'|\le2r$. For equality put both axes on one coordinate axis. The lists then consist of $0$ (16 times), $\sin^2(\Omega/2)$ (8 times), $(1-\sin\Omega)/4$ and $(1+\sin\Omega)/4$ (16 times each) and $\cos^2(\Omega/2)$ (8 times), in this order, and the largest difference is $\Delta$.

For two lists of real numbers the smallest possible largest difference in a matching is reached by the matching in increasing order. So a common report exists if and only if $2\eta\ge\|H(q)-H(q')\|_\infty$ for some admissible pair. $\square$

First posted as discussion comments on the book repository.
