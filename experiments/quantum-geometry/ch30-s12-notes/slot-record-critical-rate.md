# The extra rate that recovers the address from the unordered record

Supports one paragraph of §30.12.1 of *Geometric Intuition for Quantum Computing*: "For the direction measurement in §30.7, the required extra rate is the difference of stationary entropy rates $r=h(O)-h(S)$ in bits per frame. Below $r$, even a list selected using the entire infinite unordered future hits the actual address only finitely often for almost every direction. Above $r$, ranking addresses using the slots observed so far eventually recovers the integer for almost every direction. Enumerating the $262144$ ordered cells across three consecutive frames, grouping by their slots and enclosing the invariant-density integrals gives $0.54830424822<r<0.57783782261$ bits per frame." Theorem 1 proves the first three sentences. Theorem 2 and the program give the enclosure.

Lemma numbers refer to [the lemma note](direction-ergodic-lemmas.md).

## Setting

$O_i\in\{0,\dots,63\}$ is the arithmetic gate of frame $i$ and $S_i=\{\lfloor O_i/8\rfloor,O_i\bmod8\}$ its slot. The address after $t$ frames is $h_t=64h_{t-1}+O_t$ from $h_0=1$, so $h_t$ and the word $O^t=(O_1,\dots,O_t)$ determine each other. As shown in the Setting of [the posterior note](unordered-record-posterior.md), a word $w$ of arithmetic gates is the cell $\Delta_w$ of the matrix $G_{w_1}\cdots G_{w_t}$, where $G_g=C_{d_1}C_{d_2}C_{d_3}$ for $g=16d_1+4d_2+d_3$ and $(C_0,C_1,C_2,C_3)=(K_1,K_2,K_3,N)$. These are the substeps of the map $T$ of the lemma note. Its invariant probability $\mu$ has density $2/(\pi^2\prod_j(1-x_j))$ with respect to $\lambda$ (Lemma 1), and $T^3$ is ergodic for $\mu$ (Lemma 4, frame version). So under $\mu$ the gate process $O$ is stationary and ergodic, and so is its factor $S$. Write $H$ for Shannon entropy in bits under $\mu$, and
$$h(O)=\lim_t\tfrac1tH(O^t),\qquad h(S)=\lim_t\tfrac1tH(S^t),\qquad r=h(O)-h(S).$$
Since $S^t$ is a function of $O^t$, $H(O^t\mid S^t)=H(O^t)-H(S^t)$, so $r=\lim_t\frac1tH(O^t\mid S^t)$. The measurement itself draws the direction from $\lambda$ or from the Born law of a qubit state, and both are absolutely continuous with respect to $\mu$. $\mathcal U$ is the $\sigma$-algebra of the whole infinite slot record.

**Shannon–McMillan–Breiman theorem** (Breiman 1957, with the correction of 1960). For a stationary ergodic process $X$ with finitely many values, $-\frac1t\log_2\Pr(X_1,\dots,X_t)\to h(X)$ almost surely. Applied to $O$ and to $S$ under $\mu$, it gives
$$-\tfrac1t\log_2\mu(\Delta_{O^t})\to h(O),\qquad-\tfrac1t\log_2\mu(\Sigma_t)\to h(S)\qquad\mu\text{-almost surely},\tag{1}$$
where $\Sigma_t$ is the union of the cells of all words whose slots are $S_1,\dots,S_t$. Since $\lambda$ and every Born law are absolutely continuous with respect to $\mu$, (1) also holds almost surely for those laws.

- L. Breiman, "The individual ergodic theorem of information theory," *Ann. Math. Statist.* 28 (1957), 809–811, doi:10.1214/aoms/1177706899.
- L. Breiman, "Correction notes: Correction to 'The individual ergodic theorem of information theory'," *Ann. Math. Statist.* 31 (1960), 809–810, doi:10.1214/aoms/1177705812.

## Lemma A. Polynomial comparison of $\mu$ and $\lambda$

Let $w$ be a word of $t$ frames and $n=3t$. Then the column ratio of $\Delta_w$ is at most $n+1$, and
$$\tfrac2{\pi^2}\lambda(\Delta_w)\le\mu(\Delta_w)\le\tfrac2{\pi^2}(n+1)^3\lambda(\Delta_w).$$

*Proof.* A corner child with sums $(a,a+b,a+c)$ has ratio at most one more than its parent's, and a centre child has ratio at most $2$ (Lemma 2.1), so the ratio after $n$ substeps is at most $n+1$. The density is at least $2/\pi^2$ because $\prod_j(1-x_j)\le1$. The set $\{x_j\ge n/(n+1)\}$ is the cell of $n$ corner substeps at vertex $j$. Every other cell of depth $n$ has interior disjoint from it, so it lies in $\{x_j\le n/(n+1)\}$ for every $j$. There the density is at most $\frac2{\pi^2}(n+1)^3$. For the three cells at a root vertex, $\lambda=1/(n+1)^2$. The $x_j$-marginal of $\mu$ is $-8\ln x/(\pi^2(1-x^2))\le\frac8{\pi^2}\cdot\frac1{x(1+x)}\le\frac{32}{3\pi^2}$ on $[\frac12,1]$, so $\mu\le\frac{32}{3\pi^2(n+1)}\le\frac2{\pi^2}(n+1)^3\lambda$ for $n\ge3$. $\square$

## Lemma B. The future record changes a posterior by a polynomial factor

Almost surely under $\lambda$, for every word $w$ of $t$ frames,
$$\Pr_\lambda(O^t=w\mid\mathcal U)\le(3t+1)^6\,\Pr_\lambda(O^t=w\mid S^t)\le(3t+1)^9\,\frac{\mu(\Delta_w)}{\mu(\Sigma_t)}.$$

*Proof.* Fix $m\ge1$ and let $F$ be the event that frames $t+1,\dots,t+m$ have the observed slots. By Lemma 3, $\Pr_\lambda(F\mid\Delta_v)$ lies between $\kappa_v^{-3}\lambda(F')$ and $\kappa_v^3\lambda(F')$ for every word $v$ of $t$ frames, where $F'$ is the same event for the first $m$ frames and $\kappa_v\le3t+1$ by Lemma A. Hence
$$\Pr_\lambda(O^t=w\mid S^{t+m})=\frac{\lambda(\Delta_w)\Pr_\lambda(F\mid\Delta_w)}{\sum_{v\sim S^t}\lambda(\Delta_v)\Pr_\lambda(F\mid\Delta_v)}\le(3t+1)^6\frac{\lambda(\Delta_w)}{\lambda(\Sigma_t)},$$
where $v\sim S^t$ runs over the words with the observed slots. Let $m\to\infty$ and use Lévy's upward theorem for the first inequality. Lemma A gives $\lambda(\Delta_w)\le\frac{\pi^2}2\mu(\Delta_w)$ and $\lambda(\Sigma_t)\ge\frac{\pi^2}2(3t+1)^{-3}\mu(\Sigma_t)$, since $\Sigma_t$ is a union of cells. $\square$

## Theorem 1. The critical extra rate

Let the direction be drawn from the Born law of any qubit state.

1. **Below $r$.** Let $R<r$. For every $t$, let $\mathcal L_t$ be a set of at most $2^{Rt}$ integers chosen as any function of the whole infinite slot record. Then almost surely $h_t\in\mathcal L_t$ for only finitely many $t$. In particular, a reader that receives the whole slot record and $\lfloor Rt\rfloor$ further bits about the direction by depth $t$ outputs the actual $h_t$ at only finitely many depths, because for a fixed record its possible outputs form such a list.
2. **Above $r$.** Let $R>r$. Rank the words whose slots are $S_1,\dots,S_t$ by decreasing $\mu(\Delta_w)$, breaking ties by the address. Almost surely the actual word eventually has rank at most $2^{Rt}$. So $\lceil Rt\rceil$ bits, giving the rank, together with the slots seen so far, recover $h_t$ at all large depths.

*Proof.* Both statements concern events of $\lambda$-measure zero or one. Every Born law is absolutely continuous with respect to $\lambda$ (Setting of the lemma note), so it suffices to prove them under $\lambda$.

1. Choose $\varepsilon>0$ with $R+3\varepsilon<r$, and let $\theta_t=2^{-t(R+2\varepsilon)}$. Then
$$\Pr\bigl(h_t\in\mathcal L_t,\ \Pr(O^t\mid\mathcal U)\le\theta_t\bigr)=\mathbb E\Bigl[\sum_{w\in\mathcal L_t}\Pr(w\mid\mathcal U)\mathbf 1\{\Pr(w\mid\mathcal U)\le\theta_t\}\Bigr]\le2^{Rt}\theta_t=2^{-2\varepsilon t},$$
which is summable. By Borel–Cantelli, almost surely $h_t\in\mathcal L_t$ eventually forces $\Pr(O^t\mid\mathcal U)>\theta_t$. Lemma B and (1) give $\Pr(O^t\mid\mathcal U)\le(3t+1)^9\,2^{-t(r-\varepsilon)}<\theta_t$ for all large $t$, almost surely.
2. Every word ranked at or above the actual one has $\mu$-mass at least $\mu(\Delta_{O^t})$, and these words have disjoint cells inside $\Sigma_t$. So the rank is at most $\mu(\Sigma_t)/\mu(\Delta_{O^t})$, which is $2^{t(r+o(1))}$ almost surely by (1). $\square$

Once $h_t$ is recovered, its Robin margin $C\ln\ln h_t-\sigma(h_t)/h_t$ is a computable real number. Whenever it is nonzero, ball arithmetic at increasing precision certifies its sign.

## Theorem 2. Enclosure of $r$

$$h(O)-\bigl(H(S_1,S_2,S_3)-H(S_1,S_2)\bigr)\le r\le H(O_2\mid O_1,S_2,S_3),$$
and the two sides are certified to lie in the decimal enclosures
$$0.54830424822219524823\pm2.07\times10^{-21}\qquad\text{and}\qquad0.57783782260841948457\pm4.38\times10^{-21}.$$
The Arb balls behind them have radii $1.42\times10^{-21}$ and $3.06\times10^{-21}$. So $0.54830424822<r<0.57783782261$ bits per frame.

*Proof of the inequalities.* By stationarity and because conditioning does not increase entropy, $H(S_{k+1}\mid S^k)\le H(S_{k+1}\mid S_2,\dots,S_k)=H(S_k\mid S^{k-1})$. So these conditional entropies decrease, and their Cesàro means $\frac1tH(S^t)$ converge to $h(S)$. Hence $h(S)\le H(S_3\mid S_1,S_2)=H(S_1,S_2,S_3)-H(S_1,S_2)$, which gives the left inequality. For the right one,
$$H(O^t\mid S^t)=\sum_{i\le t}H(O_i\mid O^{i-1},S^t)\le12+\sum_{1<i<t}H(O_i\mid O_{i-1},S_i,S_{i+1})=12+(t-2)\,H(O_2\mid O_1,S_2,S_3).$$
Divide by $t$ and let $t\to\infty$.

$h(O)$ is the closed form $h_{\rm geom}=4.72006550035621490843\ldots$ of [the online-reader note](online-reader-memory.md) (Proposition H). Indeed $-\frac1t\log_2\lambda(\Delta_{O^t})\to h_{\rm geom}$ almost surely by that proposition, and by Lemma A and (1) the same limit with $\mu$ is $h(O)$. The three-frame entropies need the $\mu$-masses of all $64^3=262144$ cells of three frames, computed as follows.

*Masses in log coordinates.* Put $X=\ln\frac{1-x_1}{1-x_3}$ and $Y=\ln\frac{1-x_2}{1-x_3}$ on the plane section. With $x_3=1-x_1-x_2$,
$$\frac{\partial(X,Y)}{\partial(x_1,x_2)}=\Bigl(\frac1{1-x_1}+\frac1s\Bigr)\Bigl(\frac1{1-x_2}+\frac1s\Bigr)-\frac1{s^2}=\frac2{s(1-x_1)(1-x_2)}=\frac2{\prod_j(1-x_j)},\qquad s=x_1+x_2,$$
and $d\lambda=2\,dx_1dx_2$. So $dX\,dY=d\lambda/\prod_j(1-x_j)$, and $\mu(B)=\frac2{\pi^2}\operatorname{area}(XY\text{-image of }B)$. The map is one-to-one: $(1-x_1:1-x_2:1-x_3)$ is the invertible linear map $L=\mathbf1\mathbf1^{\mathsf T}-I$ applied to $x$, and logarithmic ratios determine a positive point of the projective plane. The image of a cell $\Delta_V$ is bounded by the three curves $w(s)=(1-s)P+sQ$, $0\le s\le1$, for consecutive columns $P,Q$ of $LV$. By Green's theorem its area is $\bigl|\sum_{\text{sides}}\int X\,dY\bigr|$.

*One side in closed form.* With $D=Q-P$,
$$\int X\,dY=J_{12}-J_{13}-J_{32}+\tfrac12\bigl(\ln^2Q_3-\ln^2P_3\bigr),\qquad J_{ab}=\int_0^1\ln w_a(s)\,\frac{D_b}{w_b(s)}\,ds.$$
If $D_b=0$ then $J_{ab}=0$. If $D_a=0$ then $J_{ab}=\ln P_a\ln(Q_b/P_b)$. Otherwise substitute $u=w_b$, so $w_a=c+du$ with $d=D_a/D_b$ and $c=P_a-dP_b$. Then:
- if $c>0$, $J_{ab}=\ln c\,\ln(Q_b/P_b)-\operatorname{Li}_2(-dQ_b/c)+\operatorname{Li}_2(-dP_b/c)$;
- if $c\le0$, then $du=w_a-c>0$, and $J_{ab}=\bigl[\ln d\ln u+\frac12\ln^2u+\operatorname{Li}_2(-c/(du))\bigr]_{P_b}^{Q_b}$, where the dilogarithm term is absent when $c=0$.

All dilogarithm arguments are below $1$, because $w_a>0$ along the side. So only the real dilogarithm is used.

*Cells at a root vertex.* A column of $LV$ has a zero entry exactly when the cell has a root vertex $e_j$, which happens only for the word that keeps one vertex in every substep. Its mass is the parent's mass minus those of its $63$ siblings. The program confirms that at two and three frames exactly one child of the parent has a root vertex, six cells in all. At one frame the three such cells have equal mass by the cyclic symmetry of $\mu$, so each is a third of what the other $61$ leave.

The program evaluates every side once in Arb ball arithmetic at $100$ bits (python-flint 0.9.0), forms the masses and the four entropies $H(S_1,S_2)$, $H(S_1,S_2,S_3)$, $H(O_1,O_2,S_3)$ and $H(O_1,S_2,S_3)$, and evaluates $h_{\rm geom}$ from the series of Proposition H with $S_k=\frac12(\operatorname{Li}_k(\frac12)-\operatorname{Li}_k(-\frac12))$. The upper end is $H(O_1,O_2,S_3)-H(O_1,S_2,S_3)$. All errors are carried by the balls, and the radii above are the radii of the resulting balls. $\square$

## What the program checks

`slot-record-critical-rate.py` needs python-flint 0.9.0 and runs in about $12$ seconds. It checks:

- the Jacobian identity of the log map exactly at $200$ random rational points;
- the closed form of a side integral against $40$-point Gauss–Legendre quadrature on $300$ random sides;
- two independent values: the centre child of the root has mass $1-3\mu_1$ and the corner child $\mu_1$, with $\mu_1=\frac8{\pi^2}(\frac{\pi^2}8-S_2-S_1\ln2)$ from the series;
- the masses of random two-frame cells against direct quadrature of the invariant density, without the log map;
- Lemma A's ratio bound $n+1$ and its coordinate bound $n/(n+1)$ on all cells of one and two frames;
- that exactly six cells of two or three frames have a root vertex, and that the $64$ children of every other cell of one or two frames add up to its directly computed mass, to within $10^{-20}$;
- $h_{\rm geom}$, $H(S_1,S_2)=8.6766878770164503\ldots$ and $H(S_1,S_2,S_3)=12.84844912915047\ldots$;
- the certified lower and upper ends with their radii, and the comparisons with $0.54830424822$ and $0.57783782261$.

It prints `PASS 10 checks`.
