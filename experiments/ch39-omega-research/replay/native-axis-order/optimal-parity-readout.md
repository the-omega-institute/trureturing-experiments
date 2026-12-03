# One robust frequency determines both cube-vertex counts

Fix an unknown real starting ray in the six-prime repeated bilateral gate. Let $n_+,n_-$ count its incident sign-vertex classes of the two parities. At a radius $A\ge0$, the observable $F(A)$ is the limiting frequency of positive zeta ordinates whose triples remain orthogonal throughout the displacement interval of radius $A$. One may choose radii adaptively. At every query the reported frequency may differ from $F(A)$ by any additive error of absolute value at most $\epsilon$. A single query achieves the best possible worst-case error tolerance for recovering $(n_+,n_-)$. Its radius and its guaranteed range are
$$
h=\frac{\pi}{8\log7}=0.20180740713509764\ldots,\qquad
0\le\epsilon<\tfrac12D(h)=1.6608017463825082\ldots\times10^{-7}.
$$
The nominal frequency may itself be unknown. The guarantee is for bounded absolute errors on the limiting frequencies. [Stable six-prime frequency law and the two integer rays](robust-parity-density.md)

Put $n=n_++n_-$ and $k=n_+$. The disjoint sign boxes give $F(A)=nP_-(A)+kD(A)$, where $D=P_+-P_-$ is the separation of the two isolated parity classes. For $a_p=\log p/\pi$ their product formula gives
$$
D(A)=\prod_p\max\{0,\min(a_pA,\tfrac14-a_pA)\}.
$$
This function is positive between zero and $\pi/(4\log13)$ and vanishes elsewhere. On its positive interval the log of each factor is strictly concave. At $A=h$ the factor for 7 changes from increasing to decreasing. Write $K_p=\log p/(2\log7-\log p)$ for $p=11,13$. The left and right derivatives of $\log D$ multiplied by $h$ are respectively $4-K_{11}-K_{13}$ and $2-K_{11}-K_{13}$. Both $K_p$ lie strictly between one and two, since $7<p$ and $p^3<7^4$. Thus $h$ is the unique maximizer and
$$
D(h)=\frac{(\log2)(\log3)(\log5)(\log7)\log(49/11)\log(49/13)}{(8\log7)^6}
=3.3216034927650164\ldots\times10^{-7}.
$$

**Recovery from the single reading.** Each of the four source sign vertices up to simultaneous reversal has at most four incident target vertices. Indeed, the equation $(Os)\cdot t=-1$ and two coordinates of $t$ determine at most one value of the remaining sign when its coefficient is nonzero. Hence $0\le k\le n\le16$. At $h$ the class mass satisfies $P_-(h)>17D(h)$. To verify this exactly, put $S=P_++P_-$. The contribution of each prime $p=2,3,5$ to $S(h)/D(h)$ is $4\log7/\log p-3$, and each of the other three contributes one. The three factors are greater than $7,3,5/3$, respectively, by $7^2>2^5$, $7^2>3^3$ and $7^6>5^7$. Consequently $S(h)/D(h)>35$ and $P_-(h)=(S(h)-D(h))/2>17D(h)$.

For fixed $n$ the predicted readings $nP_-(h)+kD(h)$ are spaced by $D(h)$. Between successive values of $n$ their groups are separated by at least $P_-(h)-16D(h)>D(h)$. Compute these finite predictions and take the nearest one to the reported reading. An error strictly smaller than $D(h)/2$ recovers $n$ and $k$ uniquely. The two known integer rays have $(n,k)=(1,1),(1,0)$, so the smallest separation is attained.

**Upper bound for arbitrary protocols.** At every queried $A$, return the midpoint between the two integer rays' true readings. It is within $D(A)/2\le D(h)/2$ of either. This produces the same complete transcript for the two rays, even if later queries depend on earlier replies. At or above that error, any protocol with a guaranteed answer fails on at least one of them. The same argument covers arbitrary internal random choices for protocols claiming certain recovery. [Interval and finite-grid replay](optimal-parity-readout.py)
