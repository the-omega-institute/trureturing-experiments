# Shutter times for unlabelled angles, and two Hopf readings through one unknown gate

Section 38.18.2 states two sharp results about reading the S arc with weak instruments. The first concerns four angles whose order in time is lost. The second concerns two Hopf readings through a gate that is not known. This note proves both. The program `s-arc-shutter-times.py` does the finite part of the proofs in exact rational arithmetic.

## 1. The question

Along the S arc with constant speed the angle between the tangent and the tangent at the join is $|a+vt|$, with a signed start $a$ and $v>0$. The instrument opens at known times $t_1<\dots<t_n$ and returns the list of the angles without saying which angle belongs to which time. The list is therefore known as a sorted list.

*Equal steps are not enough.* At the times $0,1,2,3,4$ the tracks $1+2t$ and $-7+4t$ both give $1,3,5,7,9$.

*Three times are not enough.* For $0<u<v$, $g=u/v$ and $a=-(v+gu)/2$ the tracks $a+t$ and $a+gt$ have the same list at $0,u,v$, because $a+u=-(a+gv)$ and $a+v=-(a+gu)$.

For a schedule $T=(t_1,\dots,t_4)$ let $G(T)$ be the infimum of $D/|v-v'|$ over pairs of tracks with $v\ne v'$, where $D$ is the largest difference of the two sorted lists. Tracks may be scaled down, so the finite length of the arc does not change $G$. If each reading has an error of at most $\varepsilon$, two tracks that fit the same readings have $D\le2\varepsilon$, so their speeds differ by at most $2\varepsilon/G(T)$. The midpoint of the two lists shows that this is sharp, as soon as the extremal tracks fit on the arc.

## 2. Reduction to intervals

Scale the speeds to $1+w$ and $w$ with $w\ge0$ (the value $w=0$ is a limit and does not change the infimum). The largest difference of sorted lists is the least one over all matchings, and $\bigl||x|-|y|\bigr|=\min_{s=\pm1}|x-sy|$. So $G(T)$ is the infimum, over permutations $p$, signs $s_i$, starts $a,a'$ and $w\ge0$, of
$$\max_i\bigl|a-s_ia'+t_i+w(t_i-s_it_{p(i)})\bigr|.$$
The two numbers $a-a'$ and $a+a'$ are free and act on the rows with $s_i=1$ and $s_i=-1$. The least maximum is half the larger of the two ranges. For rows $i<j$ with equal signs put
$$D_{ij}=t_j-t_i>0,\qquad B_{ij}=D_{ij}-s_i(t_{p(j)}-t_{p(i)}).$$

**Lemma.** A pattern $(p,s)$ admits an error less than $\tau/2$ for some $w\ge0$ if and only if for all pairs with equal signs $D<\tau$ or $B<0$, and for all two such pairs $|BD'-B'D|<\tau(|B|+|B'|)$ unless $B=B'=0$.

*Proof.* The condition $|D+Bw|<\tau$ describes an open interval in $w$. For $B\ne0$ its centre is $-D/B$ and its half length $\tau/|B|$. It meets $[0,\infty)$ if and only if $D<\tau$ or $B<0$. Two of these intervals meet if and only if the second condition holds. Finitely many open intervals and the half line $[0,\infty)$ have a common point if and only if every two of them do. $\square$

For a fixed rational schedule the least maximum over $w$ is attained at $w=0$ or at a crossing of two of the lines $\pm(D+Bw)$. The program evaluates all of them for the 384 patterns.

## 3. The times 0, 1, 2, 5

**Proposition 1.** The times $0,1,2,5$ determine $a$ and $v$, and $G(0,1,2,5)=\frac16$. So the speeds of two tracks that fit the same readings up to $\varepsilon$ differ by at most $12\varepsilon$ per unit of time.

*Proof.* Let $a+t_i=s_i(a'+gt_{p(i)})$. If all signs are equal, comparing the largest distances gives $g=1$. Then $s=1$ gives $a=a'$, and $s=-1$ requires a schedule that is symmetric about its middle, which $0,1,2,5$ is not. If both signs occur, two rows with equal signs determine $g$ and then the two sign classes determine $a\pm a'$. The program finds no solution among all patterns. The value $\frac16$ is the exact minimum of section 2. It is attained by $(a,v)=(-55,20)$ and $(-53,8)$ with the lists $15,35,45,55$ and $13,37,45,53$. $\square$

## 4. The best four times in a fixed interval

**Theorem.** Among all schedules $0<x<y<1$ together with the end points $0$ and $1$, the largest value of $G$ is $\frac1{18}$. It is attained only by $(0,\frac19,\frac49,1)$ and its reversal $(0,\frac59,\frac89,1)$.

*Proof.* The value at $(0,1,4,9)$ is $\frac12$ by the finite minimum, attained by $(a,v)=(-\frac{199}{20},\frac95)$ and $(-\frac{189}{20},\frac45)$. Dividing the times by 9 gives $\frac1{18}$. Reversing the time maps a track $(a,v)$ to $(-a-v,v)$ and preserves the lists, so assume $x+y\le1$. It remains to find, for every other point of this triangle, a pattern that satisfies the strict conditions of the lemma with $\tau=\frac19$. All $D$ and $B$ are linear in $(x,y)$, so the conditions are inequalities of degree at most 2 with rational coefficients. The program covers the triangle by rational boxes and bounds the inequalities on each box from the centre. Around $(\frac19,\frac49)$, where the conditions become equalities, it uses $(x,y)=(\frac19,\frac49)+r(\xi,\zeta)$ with $\max(|\xi|,|\zeta|)=1$, and compares the terms of order 0, 1 and 2 in $r$ for sectors of directions and all $0<r\le\frac1{128}$. The same method is used around $(\frac12,\frac12)$. $\square$

The four times have to be different. At $(\frac12,\frac12)$ two of the readings are simultaneous. A double value in the list then marks the middle reading, and $G(0,\frac12,\frac12,1)=\frac14$.

For a total duration $T$ the theorem gives the sharp bound $36\varepsilon/T$ for the difference of the speeds.

## 5. Two Hopf readings through one unknown gate

In the finite readout model of section 38.18.2 the gyroscope is turned by $\theta$ about the normal of the plane when the outer semicircle is half finished, and by $2\theta$ on the S arc, with $0<\theta\le\pi/8$. The attitude is read at the start and at half time with the probe $n=(1,1,1)/\sqrt3$. Both readings of one path pass through the same unknown gate or word of gates $q\mapsto Lq\bar R$. The two readings together are a vector in $\mathbb R^6$.

**Proposition 2.** The least distance between the reading pairs of the two paths over all gates is $2\sqrt{2/3}\,\sin(\theta/2)$.

*Proof.* Conjugation by a Hurwitz unit is a signed permutation of $i,j,k$. So the first reading is a vertex $w$ of the cube with vertices $(\pm1,\pm1,\pm1)/\sqrt3$, and the second is $w$ turned by $\theta$ or $2\theta$ about a signed coordinate axis. Different vertices have the distance at least $2/\sqrt3$, which exceeds $2\sqrt{2/3}\sin(\pi/16)$. For equal vertices move $w$ to $n$ and the axis of the outer path to $+k$ by a signed permutation $M$. It maps a rotation about $e$ to the rotation about $\det(M)Me$ by the same angle. Let $A$ be the second reading of the outer path and $B_e$ that of the S arc with the directed axis $e$. With $z=\tan(\theta/2)$ Rodrigues' formula gives
$$A\cdot(B_k-B_e)=\frac{8z^2}{3(1+z^2)^3}\,\pi_e(z),$$

| $e$ | $+i$ | $-i$ | $+j$ | $-j$ | $+k$ | $-k$ |
| --- | --- | --- | --- | --- | --- | --- |
| $\pi_e$ | $3+z-z^2+z^3$ | $1+3z+z^2-z^3$ | $3-z-z^2-z^3$ | $1-3z+z^2+z^3$ | $0$ | $4(1-z^2)$ |

Since $\tan\frac\pi{16}<\frac15$, all entries except the one for $+k$ are positive. So the nearest reading has the same axis. Then $A$ and $B_k$ differ by a turn of $\theta$ on a circle of radius $\sqrt{2/3}$. Equal gates attain this distance. $\square$

If errors are measured in the norm of $\mathbb R^6$, the two paths can be told apart exactly as long as the error is less than half of it, $\sqrt{2/3}\,\sin(\theta/2)$. At this value the midpoint of the two nearest pairs is a common reading.

First posted as discussion comments on the book repository.
