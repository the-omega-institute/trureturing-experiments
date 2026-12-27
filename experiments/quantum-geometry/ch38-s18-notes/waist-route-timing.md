# When an uncertain duration hides the number of right-angle turns

Section 38.18.4 compares two routes on the waist sphere that run at the same constant speed. One turns once by a right angle, the other twice in the same sense. This note proves the relative half-widths of the duration at which the two routes can no longer be told apart: from the end only ($4.70219\,\%$), from one common shutter ($54.6918\,\%$), from the end together with one or two common shutters ($63.7214\,\%$ and $74.4521\,\%$). It also proves which shutter time gives the largest gap, with the change at $7.5015\,\%$. The program `waist-route-timing.py` checks the constants, the formulas for the areas and the optimum of the shutter time.

## 1. Routes, closed prefixes and readings

Let $k=1+\sqrt2$. Route 1 has the legs $(P,P)$. Route 2 has the legs $(e,b,e)$ with $b=2\arctan(k\tan e)$ and half length
$$P=\pi(e)=e+\arctan(k\tan e).$$
Both turn left by a right angle at each corner, and all legs are arcs of great circles on the unit sphere. The speed is fixed, so lengths measure time. All statements concern small $P$. The function $\pi$ is increasing; let $E=\pi^{-1}$.

After the length $s$ the prefix is closed by the shortest great circle arc to the start. Parallel transport around the closed prefix turns the tangent plane at the start by the enclosed area $\alpha$, so its rotor is $(1+Ti)/\sqrt{1+T^2}$ with $T=\tan(\alpha/2)$ and the start as the axis $i$. The reading is the image of $i$ under a gate, $R_uR_\alpha R_v^{-1}i$ with two right-trigram rotations $R_u$, $R_v$.

**Areas.** A triangle with the vertices $x,y,z$ has $\tan(\alpha/2)=\det(x,y,z)/(1+x\cdot y+y\cdot z+z\cdot x)$.

(a) For a right angle between the legs $v$ and $w$ this gives $T=\tan\frac v2\tan\frac w2$. So while the second leg is being traversed, a first leg $v$ gives
$$T_s(v)=\tan\frac v2\tan\frac{s-v}2 .$$
By $2\sin\frac v2\sin\frac{s-v}2=\cos(v-\frac s2)-\cos\frac s2$ and $2\cos\frac v2\cos\frac{s-v}2=\cos(v-\frac s2)+\cos\frac s2$, the function $T_s$ is symmetric about $v=\frac s2$ and strictly increasing on $(0,\frac s2)$. At the end of route 1, $T=\tan^2\frac P2$.

(b) On the last leg of route 2, with the start $(1,0,0)$, the second corner is $B=(\cos e\cos b,\sin e\cos b,\sin b)$ and the last leg starts in the direction $(\sin e,-\cos e,0)$. After the part $s'$ of the last leg, with $y=\tan\frac{s'}2$, $J=\sin e$, $C=\cos e\sin b$ and $D=1+\cos e\cos b$, the added triangle has the half tangent $yC/(D+yJ)$. With $M=\tan\frac e2\tan\frac b2$ the addition theorem gives
$$T=\frac{M(D+yJ)+yC}{D+yJ-MyC}.$$
For the complete route 2, $T=k\tan e\sin e=(1+\cos e)M$. Directly: with the middle leg on the equator, the two ends have the latitude $e$ and the difference of longitude $b$. The angle $\beta$ between the meridian and the closing arc satisfies $\cot\beta=\sin e\tan\frac b2$, and the area is $2(\pi-\beta)+\pi-2\pi=\pi-2\beta$.

**Lemma 1.** For two rotation angles $\alpha,\alpha'\in[0,\frac\pi4)$ with half tangents $T,T'$ the least distance between readings, over all pairs of gates, is
$$\frac{2|T-T'|}{\sqrt{(1+T^2)(1+T'^2)}},$$
and equal gates attain it.

*Proof.* $R_v^{-1}i$ is one of $\pm j,\pm k$, so $R_\alpha R_v^{-1}i$ has the entries $0,\pm\sin\alpha,\pm\cos\alpha$ in some order, and $R_u$ is a signed permutation. The inner product of two such vectors is largest if both are ordered in the same way with equal signs, because $0\le\sin\alpha<\cos\alpha$. Then it is $\cos(\alpha-\alpha')$, and the distance is $2\sin\frac{|\alpha-\alpha'|}2$. Equal gates give this value. $\square$

So a reading determines $T$, and equal $T$ with equal gates gives equal readings. Each candidate route chooses its own half length in $[a,b_*]=[p_0-d,p_0+d]$ with $0\le d<p_0$.

## 2. Only the end is read

Put $t_1(P)=\tan^2\frac P2$ and $t_2(P)=k\tan e\sin e$ with $e=E(P)$. Both increase strictly. For small $P$, $t_1=\frac14P^2+O(P^4)$ and $t_2=b_0P^2+O(P^4)$ with $b_0=\frac k{(1+k)^2}=\frac{\sqrt2-1}2<\frac14$, because $P=(1+k)e+O(e^3)$. So $t_1>t_2$.

**Proposition 1.** The two routes can have the same end reading if and only if $d\ge d_1$, where $d_1$ is the only root of $t_1(p_0-d)=t_2(p_0+d)$, and
$$\frac{d_1}{p_0}\to\beta=\frac{1-2\sqrt{b_0}}{1+2\sqrt{b_0}}=0.0470218995\ldots\qquad(p_0\to0).$$

*Proof.* The left side decreases and the right side increases in $d$, with opposite orders at $d=0$ and $d=p_0$. So there is one root. The ranges of $t_1$ and $t_2$ over the interval are disjoint exactly for $d<d_1$. In the limit $\frac14(1-x)^2=b_0(1+x)^2$ for $x=d_1/p_0$. $\square$

## 3. One common shutter

A shutter opens at a common length $s$ that no candidate has passed at the end, so $0\le s\le2a$ with $a=p_0-d$.

**Proposition 2.** One fixed shutter separates the two routes if and only if $E(p_0+d)<p_0-d$. If the condition fails, even all prefixes with $s\le2a$ together do not separate them. The critical value satisfies $2d=\arctan(k\tan(p_0-d))$, and $d/p_0\to\frac k{k+2}=0.5469181606\ldots$

*Proof.* If the condition holds, take $s=a$. Route 1 is still on its first leg, $T=0$. Route 2 has a first leg $e\le E(p_0+d)<a$ and its second corner at $2P-e>P\ge a$, so $T=T_a(e)>0$, with a positive minimum over the compact interval.

If it fails, let route 1 have $P=a$, and let route 2 have the first leg $e=a$. Its half length $a+\arctan(k\tan a)$ is at most $p_0+d$, because $E$ is increasing. Both turn at $s=a$. The second leg of route 2 is $2\arctan(k\tan a)>a$. So for all $s\le2a$ the prefixes agree.

Equality means $p_0+d=\pi(p_0-d)$. In the limit $2d=k(p_0-d)$. $\square$

## 4. The best time for one shutter

Let the half lengths range over $p_0[l,u]$ with $l=1-\rho$, $u=1+\rho$, and let the shutter open at $s=xp_0$, $0\le x\le2l$. Put $c=\frac1{1+k}=\frac1{2+\sqrt2}$, so that the legs of route 2 with half length $pp_0$ are $cpp_0,2(1-c)pp_0,cpp_0$ up to $O(p_0^3)$.

**Theorem 1.** For fixed $\rho$ the largest gap over all shutter times is $\frac{p_0^2}2\max\{E,L\}+O(p_0^4)$ with
$$E=\max\bigl(0,\min\{c(1-c)l^2,\ cu(l-cu)\}\bigr),\qquad L=(1-c)\,u\max\bigl(0,2(1-c)l-u\bigr).$$
The times $x=l$ and $x_*=2(1-c)l+cu$ reach the two terms. The later time is better for $\rho<\rho_*$, and for larger $\rho$ the time $x=l$ is better as long as the gap is positive, with
$$\rho_*=\frac{y-1}{y+1},\qquad y=1-c+\sqrt{(1-c)^2-c},\qquad\rho_*=0.0750147505\ldots$$

*Proof.* By section 1, $4T/p_0^2$ converges uniformly, with an error $O(p_0^2)$, to
$$F_1(x,p)=p(x-p)_+,\qquad F_2(x,p)=\begin{cases}cp(x-cp)_+,&x\le(2-c)p,\\2(1-c)p\,[x-2(1-c)p],&x\ge(2-c)p,\end{cases}$$
for the routes 1 and 2. The last line is the area of a planar quadrilateral. By Lemma 1 the distance is $2|T-T'|(1+O(p_0^4))$, so the gap is $\frac{p_0^2}2$ times the distance of the ranges of $F_1(x,\cdot)$ and $F_2(x,\cdot)$ on $[l,u]$, up to $O(p_0^4)$. Two signs are possible.

*$F_2$ above $F_1$.* For $x\le l$, $F_1=0$ and every $F_2(\cdot,p)$ is non-decreasing. At $x=l$ all $p$ are on the first line. If $cu<l$, then $cp(l-cp)$ is concave in $p$, and its minimum is at an end: this is $E$. For $l\le x\le(1+c)l$ still $x\le(2-c)p$, because $c<\frac12$. There $F_2(\cdot,p)$ has a slope of at most $cu<l$, while $F_1(\cdot,l)$ has the slope $l$, so the difference does not grow. For $x\ge(1+c)l$ take $p=l$ in both. On the first line $F_1-F_2=(1-c)l[x-(1+c)l]\ge0$. On the second line $F_1-F_2=l[(4(1-c)^2-1)l-(1-2c)x]\ge(1-2c)^2l^2\ge0$ for $x\le2l$. If $cu\ge l$, then for $x\le l$ the choice $p=u$ gives $F_2=0$. For $l\le x\le(1+c)l$ the choice $p=l/c\le u$ gives $F_2=l(x-l)=F_1(x,l)$. So there is no positive difference.

*$F_1$ above $F_2$.* This needs $x>u$. The function $p(x-p)$ is concave, and $x\le2l\le l+u$, so its minimum on $[l,u]$ is $u(x-u)$. Let $u\le2(1-c)l$. The first line at $p=u$ is valid for $x\le(2-c)u$ and gives the upper bound $u(x-u)-cu(x-cu)$, which increases in $x$. The second line at $p=l$ is valid for $x\ge(2-c)l$ and gives the bound $u(x-u)-2(1-c)l[x-2(1-c)l]$, which does not increase. They meet at $x_*$, and $(2-c)l\le x_*\le(2-c)u$, $x_*\le2l$. The common value is $u(1-c)[x_*-(1+c)u]=L$. At $x_*$ the first line increases with $p$ on $[x_*/(2-c),u]$, because $x_*\ge2cu$, and the second line decreases with $p$ on $[l,x_*/(2-c)]$, because $x_*\le4(1-c)l$. So the maximum of $F_2$ is at an end, and $L$ is reached. For $u>2(1-c)l$ enlarge the interval from $[l,2(1-c)l]$ to $[l,u]$. Both ranges grow, and there was no positive difference before.

*Order.* The difference of the two terms in $E$ is $c(u-l)[l-c(u+l)]$, so $E=c(1-c)l^2$ for $u\le kl$. With $y=u/l$ the equation $L=E$ is $y^2-2(1-c)y+c=0$. At $y=1$, $L=(1-c)(1-2c)l^2>c(1-c)l^2=E$. The larger root is the value above, and the smaller one is less than 1. $\square$

The gap at $x=l$ stays positive until $cu=l$, that is $\rho=\frac k{k+2}$, in agreement with Proposition 2.

## 5. The end together with common shutters

Every candidate also reports the reading at its own end, without the time. Let $L=p_0-d$, $U=p_0+d$, $A=E(U)$, and
$$M(e)=2\arctan\sqrt{k\tan e\sin e},\qquad a_0=M^{-1}(L).$$

**Theorem 2.** With one common shutter chosen in advance the routes can be separated if and only if $A<L+a_0$. With two shutters chosen in advance they can be separated if and only if $A<2L$, and then the times $L$ and $2L$ suffice. If $A\ge2L$, all common prefixes with $s\le2L$ and the end together do not separate them. The critical $d/p_0$ tend to
$$\frac{\mu-\lambda}{\mu+\lambda}=0.6372143802\ldots,\qquad\frac{2-\lambda}{2+\lambda}=0.7445208382\ldots,\qquad\lambda=\frac1{1+k},\ \mu=1+\frac1{2\sqrt k}.$$

*Proof.* Let route 2 have the first leg $e$ and route 1 the half length $P$. Equal ends mean $P=M(e)$. For small $e$, $M(e)<\pi(e)$ because $2\sqrt k<1+k$, and $M(e)>2e$ because $k\cos e>1$. So the pairs with equal ends are exactly those with $a_0\le e\le A$ and $P=M(e)$. All other pairs are separated by the end.

For such a pair both prefixes have $T=0$ if $s\le e$. For $e<s<M(e)+e$ route 2 is past its first corner. Its second corner is at $2\pi(e)-e>M(e)+e$, because $\pi(e)>M(e)$ and $\pi(e)>2e$. So $T=T_s(e)>0$. Route 1 has $T=0$ or $T=T_s(M(e))$, and $T_s(v)=T_s(w)$ holds only for $v=w$ or $v+w=s$. So the prefixes differ. At $s=M(e)+e$ they agree.

*One shutter.* If $A<L+a_0$, take $s=\frac12(A+L+a_0)$. For all pairs $e\le A<s<L+a_0\le M(e)+e$, and $s<2L$ because $2a_0<M(a_0)=L$. If $A\ge L+a_0$, then a shutter at $s\le A$ does not separate the pair $e=A$. For $A<s\le2L$ the increasing function $M(e)+e$ runs from $L+a_0\le A$ to $M(A)+A\ge2L$ on $[a_0,A]$, so it takes the value $s$ at some $e$, and this pair is not separated.

*Two shutters.* Let $A<2L$. If $e<L$, then at $s=L\le M(e)$ route 1 has $T=0$. Route 2 is between its corners, because $2\pi(e)-e>\pi(e)>M(e)\ge L$. If $L\le e\le A$, then at $s=2L\le2e<M(e)$ route 1 has $T=0$, and $e<2L<2\pi(e)-e$. If $A\ge2L$, the pair $e=A$, $P=M(A)>A$ has $T=0$ for all $s\le2L$ and equal ends.

*Limits.* $A/U\to\lambda$ and $a_0/L\to\frac1{2\sqrt k}$. So the critical ratios $U/L$ tend to $\mu/\lambda$ and $2/\lambda$. $\square$

For $p_0=\frac1{64}$ the thresholds are $0.6371955798\ldots$ and $0.7445046730\ldots$

First posted as discussion comments on the book repository.
