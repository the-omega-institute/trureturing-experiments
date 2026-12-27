# What the unordered record leaves unknown about the address

Supports three paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing* on the infinite unordered slot record of one spherical direction measurement:

- **list hits.** "At depth $t$, let the reader use the entire record to list at most $L$ integers. The optimal average probability $S_{t,L}$ of including the actual $h_t$ satisfies $S_{t,L}\asymp(1+\ln L)/t^2$ whenever $\ln L=o(t)$, with constants uniform over qubit states." and "Even a list chosen after reading the entire unordered record has probability at most $O(1/(t(\ln t)^2))$ of containing the actual address when its size is at most $\exp(Ct/(\ln t)^2)$. Summing over depths gives only finitely many hits almost surely." (Theorem 3 and the remark after it);
- **conditional min-entropy.** "For almost every infinite record $\mathcal U$, the largest individual posterior decays exponentially. More precisely, $\liminf_t-\log_2(\max_m\Pr(h_t=m\mid\mathcal U))/t>1/350$. For $27$ of the $28$ off-diagonal slots, both orientations have a positive lower likelihood ratio for every past and future, and some of these slots recur with positive frequency." (Proposition 1 and Theorem 2);
- **last hit.** "Every reader satisfies $\Pr(W\ge T)=O((\ln T)/T^2)$. A reader using only the frames seen so far attains the same order, so its $W$ has finite mean and infinite second moment." (Theorem 4).

Lemma numbers refer to [the lemma note](direction-ergodic-lemmas.md).

## Setting

The ordered gate of a frame is its arithmetic gate $g=16d_1+4d_2+d_3\in\{0,\dots,63\}$, and the address is $h_t=64h_{t-1}+g_t$ from $h_0=1$. By the book's rule (§39.11), a blueprint centre appends the digit $3$ and keeps the vertex offset, and a blueprint corner $b\in\{1,2,3\}$ at offset $o$ appends the digit $o+b-1\bmod3$ and moves the offset to that digit. The blueprint corner child lists the kept vertex first and the other two in cyclic order, so the offset is the cyclic shift between the child's vertex order and the root's. Hence a corner digit $d\in\{0,1,2\}$ names the kept vertex in the root's order. In that order the corner keeping vertex $d+1$ has matrix $K_{d+1}$ ($K_i$ keeps $e_i$ and sends $e_j$ to $e_i+e_j$), and the centre has matrix $N$ with columns $e_1+e_2,e_2+e_3,e_3+e_1$, which commutes with the cyclic shift. So, up to the order of its columns, the cell of an arithmetic word $g_1\cdots g_t$ has matrix $G_{g_1}\cdots G_{g_t}$, where $G_g=C_{d_1}C_{d_2}C_{d_3}$ and $(C_0,C_1,C_2,C_3)=(K_1,K_2,K_3,N)$. The program checks this against the blueprint children on random words. The address determines the word. Write $g=8a+b$ with $a,b\in\{0,\dots,7\}$; the instrument records the unordered slot $s(g)=\{a,b\}$. Slots with $a=b$ are diagonal and fix the gate; the other $28$ slots each allow two gates, $8a+b$ and $8b+a$. $\mathcal U$ is the $\sigma$-algebra of the whole infinite slot record.

All probabilities are first taken under $\lambda$. The Born law of a qubit state has density at most $K=12\sqrt3/(\pi(2-\sqrt3))$ with respect to $\lambda$ (Setting of the lemma note), which transfers upper bounds to every state.

## 1. Swapping one slot

Let $V$ be a cell with column sums $c$, $G$ the next frame and $F$ any continuation with columns $y_k$. The cell $VGF$ has area $\det V\det G\det F/\prod_k(cGy_k)$. Column sums of every cell satisfy the triangle inequality (Lemma 2.1), so $c$ lies in the cone spanned by $(1,1,0),(1,0,1),(0,1,1)$. For an off-diagonal slot with gates $G,H$ put
$$\kappa(G\to H)=\frac{\det H}{\det G}\min_{c,\,y}\Bigl(\frac{cGy}{cHy}\Bigr)^3,\qquad\kappa_s=\min(\kappa(G\to H),\kappa(H\to G)),$$
the minimum over $c$ in the cone and $y$ in the simplex; put $\kappa_s=0$ for diagonal slots. For fixed $y$ the ratio is linear-fractional in $c$, and for fixed $c$ in $y$, so the minimum is attained at one of the nine pairs of a cone generator and a vertex. A pair where both forms vanish is skipped, since nearby the ratio is a mediant of the values at the other pairs. If exactly one form vanishes at some pair, $\kappa_s=0$.

The program finds that $27$ of the $28$ off-diagonal slots have $\kappa_s>0$, the exception being $\{2,5\}$, with positive values between $1/250$ and $1/4$. For example the slot $\{3,6\}$ has gates $30,51$ with determinants $2,4$, and $cG_{51}y/cG_{30}y\in[4/5,2]$, so $\kappa_{\{3,6\}}=\min(2\cdot(1/2)^3,\ \frac12(4/5)^3)=1/4$.

**Proposition 1.** Almost surely, for every $t$,
$$\max_m\Pr_\lambda(h_t=m\mid\mathcal U)\le\prod_{j\le t}\bigl(1+\kappa_{s_j}\bigr)^{-1}.$$

*Proof.* Fix an ordered word $w$ of $t$ frames and an ordered continuation $f$ of $n$ frames. For a set $A$ of off-diagonal frames of $w$, let $w^A$ swap the gates at the frames in $A$. Swapping one frame changes the area of the cell of $wf$ by a factor at least $\kappa_s$, because the cell before it has column sums in the cone and the columns after it, normalized, lie in the simplex. The intermediate words are cells too, so swapping the frames of $A$ one at a time gives $\lambda(\Delta_{w^Af})\ge\prod_{j\in A}\kappa_{s_j}\,\lambda(\Delta_{wf})$. The words $w^Af$ are distinct and have the same slots, so summing over $A$ and then over the continuations $f$ compatible with the slots of frames $t+1,\dots,t+n$ gives
$$\Pr_\lambda\bigl(w\bigm|s_1,\dots,s_{t+n}\bigr)\le\prod_{j\le t}(1+\kappa_{s_j})^{-1}.$$
Let $n\to\infty$: by Lévy's upward theorem the left side tends to $\Pr_\lambda(w\mid\mathcal U)$ almost surely, and there are countably many $w$. $\square$

## 2. Exponential decay of the posterior

**Theorem 2.** For $\lambda$-almost every record,
$$\liminf_{t\to\infty}-\frac1t\log_2\max_m\Pr_\lambda(h_t=m\mid\mathcal U)\ge\frac{127}{64000\ln2}>\frac1{350},$$
and the same holds with $\sup_\rho\max_m\Pr_\rho(h_t=m\mid\mathcal U)$ over all qubit states.

*Proof.* By Proposition 1 it suffices to show $\liminf_t\frac1t\sum_{j\le t}\ln(1+\kappa_{s_j})\ge127/64000$.

*Balanced frames.* A segment (Lemma 2.2) after the first starts with column ratio at most $3$, and keeps one vertex for $k$ substeps with conditional probability at most $\min(1,27/(k+3)^2)$ (Lemma 2.3). So its conditional mean length is at most $3+27\sum_{n\ge6}n^{-2}<7.91$. Chow's strong law for martingale differences gives at least $n/7.91$ segment ends in the first $n$ substeps, eventually. Moving each end to the next frame boundary gives column ratio at most $5$ there (Lemma 2.4), and one boundary receives at most three ends. So the frames that start with column ratio at most $5$ have lower density at least $1/7.91>1/8$.

*Calibration.* At such a frame, with column sums $c$ normalized to maximum $1$ and minimum at least $1/5$, the next gate is $g$ with conditional probability $p_g(c)=\det G_g\prod_ic_i/\prod_j(cG_g)_j$. Since $\ln(1+x)\ge x-x^2/2$,
$$\mathbb E\bigl[\ln(1+\kappa_{s_{j+1}})\bigm|\text{past}\bigr]\ge\sum_gp_g(c)\bigl(\kappa_{s(g)}-\kappa_{s(g)}^2/2\bigr)>\frac{127}{8000}.$$
The last inequality is a finite computation. Fix the position of the largest coordinate. Cover the other two by squares $[\frac i{20},\frac{i+1}{20}]\times[\frac k{20},\frac{k+1}{20}]$ with $4\le i,k\le19$, dropping the squares on which the triangle inequality fails ($\frac{i+1}{20}+\frac{k+1}{20}<1$). On each square replace every $p_g$ by its minimum over the four corners. This is a lower bound because $\ln p_g$ is concave in $(\ln c_i)$: a linear function minus logarithms of sums of exponentials. The least value over all squares lies in $(0.01589973,0.01589974)$.

*Strong law.* The terms $\ln(1+\kappa_{s_j})\in[0,\ln\frac54]$ are bounded, and the indicator of a balanced start is known before the frame. The bounded martingale differences $\mathbf1_{\text{balanced}}(\ln(1+\kappa_{s_j})-\mathbb E[\cdot\mid\text{past}])$ average to $0$. Together with the lower density $1/8$ this gives the claim, and $127/(64000\ln2)=0.0028628\ldots>1/350=0.0028571\ldots$

*Every qubit state.* For a state $\rho$ with Born density $f_\rho$ with respect to $\lambda$, $\Pr_\rho(w\mid\mathcal U)=\mathbb E_\lambda[f_\rho\mathbf1_w\mid\mathcal U]/\mathbb E_\lambda[f_\rho\mid\mathcal U]\le K\Pr_\lambda(w\mid\mathcal U)/\mathbb E_\lambda[f_\rho\mid\mathcal U]$. The density is a positive multiple, bounded above and below uniformly in $\rho$, of $1+r\cdot x$, where $x$ is the measured unit vector and $|r|\le1$. Its conditional mean is at least a constant times $1-|\mathbb E_\lambda[x\mid\mathcal U]|$. This is positive because the conditional law of the direction given $\mathcal U$ has no atoms: every direction lies in at most six cells of each depth, so its posterior is at most six times the largest cell posterior, which tends to zero by the decay just proved. So the factor depends on the record but not on $\rho$, and does not change the exponent. $\square$

## 3. Lists at one depth

Let $S_{t,L}(\rho)$ be the largest probability, over all rules that map the whole record to a list of at most $L$ integers, that the list contains $h_t$.

**Theorem 3.** There are constants $0<c<C$ such that for every qubit state $\rho$ and all integers $L=L(t)\ge1$ with $\ln L=o(t)$, for large $t$,
$$c\,\frac{1+\ln L}{t^2}\le S_{t,L}(\rho)\le C\,\frac{1+\ln L}{t^2}.$$

*Upper bound.* Let $N_t$ be the number of frames $j\le t$ with slot $\{3,6\}$. By Proposition 1 every word has posterior at most $(4/5)^{N_t}$, so a list chosen from $\mathcal U$ hits with conditional probability at most $\min(1,L(4/5)^{N_t})$. With $r=4/5$ and $b=\lceil\ln L/\ln\frac54\rceil$,
$$\Pr_\lambda(\text{hit})\le\mathbb E\,r^{(N_t-b)_+}=(1-r)\sum_{j\ge0}r^j\Pr(N_t\le b+j).$$
We show $\Pr(N_t\le k)\le C'(k+1)/t^2$ for $k+1\le t/(2\mu)$, with a constant $\mu$ fixed below. The terms with $b+j+1\le t/(2\mu)$ then contribute $O((1+b)/t^2)$, and the rest are exponentially small since $b=o(t)$. The bound transfers to $\rho$ with the factor $K$.

At a frame boundary with column ratio at most $5$, the next frame has slot $\{3,6\}$ (gate $30$ or $51$) with conditional probability at least $p_0=1/125$ (the program, by the same corner rule). Run a trial at such a boundary: read one frame; it succeeds if the slot is $\{3,6\}$. After the trial frame the column ratio is at most $8$. The next balanced boundary follows the first segment end and at most one more frame. From column ratio at most $8$, keeping one vertex for $k$ substeps has probability at most $\sum_v bc/((ka+b)(ka+c))\le3\cdot64/k^2$, where $(a,b,c)$ are the column sums with $a$ at the kept vertex. So, given the past, the time to the next trial has tail at most $\Psi(u)=\min(1,C''/(1+u)^2)$; so does the time to the first trial from the root.

Let $Z_1$ be the number of frames from the start to the end of the first successful trial, and $Z_i$ ($i\ge2$) the number from the end of the $(i-1)$-th successful trial to the end of the $i$-th. Each $Z_i$ is a sum of waiting times $V_1,V_2,\dots$, one before each trial that is still needed, each including its trial frame. Given the past, the $m$-th of these is needed with probability at most $(1-p_0)^{m-1}$, and its length has conditional tail at most $\Psi$. Split a budget $u$ as $\alpha_mu$ with $\alpha_m=6/(\pi^2m^2)$: if $Z_i>u$, some needed $V_m$ exceeds $\alpha_mu$. Hence $\Pr(Z_i>u\mid\text{past})\le\sum_m(1-p_0)^{m-1}\Psi(\alpha_mu)\ll(1+u)^{-2}$, since $\sum_m(1-p_0)^{m-1}\alpha_m^{-2}<\infty$. By conditional quantile coupling the $Z_i$ are dominated by independent copies $Z_i'$ with tail $\ll(1+u)^{-2}$ and finite mean $\mu$. Now $N_t\le k$ forces $\sum_{i\le k+1}Z_i'>t$. Take $(k+1)\mu\le t/2$. A single $Z_i'>t$ has probability $O((k+1)/t^2)$. Truncated at $t$, each $Z_i'$ has second moment $O(\ln t)$ and fourth moment $O(t^2)$. The centred sum of $k+1\le t$ terms has fourth moment $O((k+1)t^2+(k+1)^2\ln^2t)$, and exceeding $t$ requires a deviation of at least $t/2$. Markov's inequality on the fourth moment gives $O((k+1)/t^2)$.

*Lower bound.* Let $s=\lfloor\log_2L\rfloor$. If frames $s+1,\dots,t$ all have the diagonal slot $\{0,0\}$ (gate $0=K_1^3$), the first $s$ slots allow at most $2^s\le L$ ordered words, and listing their addresses padded with zeros is sure to hit. For $1\le j\le s$ let $E_j$ be the event that frame $j-1$ ends with column ratio at most $5$, frame $j$ is gate $27$ (diagonal slot $\{3,3\}$) and frames $j+1,\dots,t$ are gate $0$. These events are disjoint (the last nonzero slot differs) and contained in the event above. The cell of gate $27$ followed by $m$ zero gates has area at least $1/(200(3m+1)^2)$ (the program), so by Lemma 3 $\Pr(E_j\mid\text{balanced at }j-1)\ge1/(25000(3t+1)^2)$. Balanced boundaries have lower density at least $1/8$, so by Fatou's lemma their expected number among the first $s$ is at least $s/9$ for large $s$. This gives $\Omega(s/t^2)$. For bounded $s$, the record $0^t$ alone has probability $1/(3t+1)^2$ under $\lambda$, since $n$ corner substeps from the root give area $1/(n+1)^2$.

To make the constant uniform in $\rho$, fix the one-frame cells of the diagonal gates $0=K_1^3$ and $63=N^3$. The first is $\{x_1\ge3/4\}$ and every point of the second has all coordinates at most $3/8$, so their closures are disjoint. The Born density vanishes in at most one direction and depends continuously on the Bloch vector, so by compactness one of the two cells carries density at least a fixed $c_1>0$ for every state. Run the construction after that frame, inside the chosen cell. Its slot is diagonal, so the list size is unchanged, and the column ratio is at most $4$, so Lemma 3 compares the conditional law with $\lambda$. $\square$

In particular, if the list sizes are at most $\exp(C_2t/(\ln t)^2)$, the hit probability is $O(1/(t(\ln t)^2))$. This is summable, so almost surely such lists hit only finitely often.

## 4. The last hit with one integer per frame

A reader submits one integer $Y_t$ at each depth $t$, chosen from the record (all of it, or only the slots so far). Let $W$ be the last $t$ with $Y_t=h_t$, and $W=0$ if there is none.

**Theorem 4.** Every reader has $\Pr(W\ge T)=O((\ln T)/T^2)$ for every qubit state. Some reader that uses only the slots up to the current frame has $\Pr(W\ge T)\ge c(\ln T)/T^2$ for all large $T$. Hence $\mathbb E[W^p]<\infty$ for every reader and $0<p<2$, and that reader has $\mathbb E[W^2]=\infty$.

*Upper bound.* Map each $Y_t$ with $T\le t<2T$ to its depth-$T$ ancestor $\lfloor Y_t/64^{t-T}\rfloor$. A hit at depth $t$ means the ancestor equals $h_T$. So a hit in $[T,2T)$ implies that a list of at most $T$ integers chosen from $\mathcal U$ contains $h_T$, which has probability at most $C(1+\ln T)/T^2$ by Theorem 3. Summing over $[2^iT,2^{i+1}T)$, $i\ge0$, gives $O((\ln T)/T^2)$.

*Lower bound.* On each dyadic window $[T,2T)$, with $s=\lfloor\log_2T\rfloor$, the reader takes the at most $2^s\le T$ ordered words allowed by the first $s$ slots, which it has seen by depth $T$. It submits them in a fixed order, one per depth, each padded with zero gates to the current depth. If frames $s+1,\dots,2T$ all have slot $\{0,0\}$, one of these submissions is the actual address. The lower bound of Theorem 3, run to depth $2T$, shows that this has probability $\Omega((\ln T)/T^2)$, uniformly in the state. For any $T$, apply it to the next full dyadic window, which starts below $2T$.

The moments follow from $\mathbb E[W^p]=\sum_T(T^p-(T-1)^p)\Pr(W\ge T)$. $\square$

## What the program checks

`unordered-record-posterior.py` uses only the Python standard library and runs in about three seconds. It checks:

- on $3000$ random blueprint words, that reading them with the offset rule gives arithmetic gates whose product $\prod G_g$ has the same vertices as the blueprint cell;
- the gate matrices used above: $\det G_{30}=2$, $\det G_{51}=4$, $\det G_{27}=2$, $G_0=K_1^3$ with cell $\{x_1\ge3/4\}$, and $G_{63}=N^3$ with all coordinates at most $3/8$;
- the $28$ values $\kappa_s$: $27$ are positive, the exception is $\{2,5\}$, $\kappa_{\{3,6\}}=1/4$ with ratio range $[4/5,2]$, and the positive values lie between $1/250$ and $1/4$;
- with exact rationals, the calibration $\sum_gp_g(c)(\kappa-\kappa^2/2)\in(0.01589973,0.01589974)$, above $127/8000$, and $p_{30}+p_{51}>1/125$ on balanced cells;
- the mean segment bound $3+27\sum_{n\ge6}n^{-2}<7.91$ and $127/(64000\ln2)>1/350$;
- that $n$ corner substeps from the root give area $1/(n+1)^2$, and the area bounds for gate $27$ followed by zero gates;
- the identity $\mathbb E\,r^{(N-b)_+}=(1-r)\sum_jr^j\Pr(N\le b+j)$ on random laws.

It prints `PASS 11 checks`.
