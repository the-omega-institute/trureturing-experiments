# The gate vector together with a two-clock intensity

Section 38.18.4 reads the image of an axis behind a two-sided gate and one two-clock intensity at a known height. This note proves what each reading determines: the route from the vector alone, with the distance $\frac{38}{181}$, and the route and the whole address from the vector for the axis $(1,2,4)/\sqrt{21}$ and the edge $(3,5)$. The program `gate-vector-and-clock-edges.py` runs the finite enumeration with exact integers and the zeros with interval arithmetic.

## 1. The two readings

The two routes end at $q_1=\frac{745+144i}{\sqrt{575761}}$ and $q_2=\frac{756+65i}{\sqrt{575761}}$. The directions $s_p=\pm1$ of the clocks $p=2,3,5,7,11,13$ are the address. They select $u=\frac{1+s_2i+s_3j+s_5k}2$ and $v=\frac{1+s_7i+s_{11}j+s_{13}k}2$ and the gate $q\mapsto uq\bar v$. For a prepared unit axis $n$ the first reading is the vector
$$R_{uq_r\bar v}\,n=R_uR_{q_r}R_v^{-1}n .$$
There are $2\cdot64=128$ candidates. The second reading is the intensity $\sin^2\bigl(2H(s_p\log p+s_q\log q)\bigr)$ of one pair of clocks at a known height difference $H$.

**Lemma 1.** The intensity depends only on $s_ps_q$, and the two values differ by $|\sin(4H\log p)\sin(4H\log q)|$.

*Proof.* The square of the sine does not change when both signs change. Moreover $\sin^2(\alpha+\beta)-\sin^2(\alpha-\beta)=\sin2\alpha\sin2\beta$ for $\alpha=2H\log p$ and $\beta=2H\log q$. $\square$

So an edge $(p,q)$ can separate two candidates of equal vectors only if their relative signs $s_ps_q$ differ, and it does so exactly if both sines are different from zero.

## 2. The input axis $i$

**Proposition 1.** For $n=i$ the vector has the entries $0,\pm\sin\theta_r,\pm\cos\theta_r$ in some order, where $\theta_r$ is the angle of $q_r$. The two routes have disjoint sets of vectors, and the least distance between the sets is $\frac{38}{181}$. The 128 candidates give 32 vectors. Each belongs to four candidates of one route. No single edge separates all of them, and the two edges $(3,7)$, $(5,7)$ do.

*Proof.* $R_u$ and $R_v$ permute the coordinates up to signs, and $R_v^{-1}i$ is one of $\pm j,\pm k$. So $R_{q_r}R_v^{-1}i$ has the entries $0,\pm\sin\theta_r,\pm\cos\theta_r$. With $T_1=\frac{144}{745}$ and $T_2=\frac{65}{756}$ the angles satisfy $\theta_r=2\arctan T_r$ and $0<\theta_2<\theta_1<\frac\pi4$. Lemma 1 of [waist-route-timing.md](waist-route-timing.md) gives the distance
$$\frac{2(T_1-T_2)}{\sqrt{(1+T_1^2)(1+T_2^2)}}=\frac{2(144\cdot756-65\cdot745)}{575761}=\frac{120878}{575761}=\frac{38}{181}.$$
The program lists the 32 groups. For each pair in a group it computes the set of edges with different relative signs. No edge is in all these sets, and each set contains $(3,7)$ or $(5,7)$. $\square$

## 3. The axis $(1,2,4)/\sqrt{21}$

**Proposition 2.** The 128 candidates give 64 different vectors. Each belongs to exactly two candidates. They have the same route, and their relative signs of the clocks 3 and 5 are opposite. The only other edge with this property is $(11,13)$.

This is a finite enumeration with integer quaternions. So the vector and the intensity of the edge $(3,5)$ determine the route and all six directions whenever $\sin(4H\log3)\sin(4H\log5)\ne0$.

**The best zeros.** Let $H$ be the difference of the ordinates of two zeros with the numbers 270 to 649. There are 72010 pairs. The half distance $\frac12|\sin(4H\log3)\sin(4H\log5)|$ of the two intensities is largest for the numbers 456 and 468, with the value $0.499990859984\ldots$ The second best pair is smaller by more than $10^{-9}$.

First posted as discussion comments on the book repository.
