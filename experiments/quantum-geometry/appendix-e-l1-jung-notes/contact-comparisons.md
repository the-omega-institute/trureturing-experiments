# Cross-group comparisons for contact weights

This note supports four passages of section E.8.1.19.5 of *Geometric Intuition for Quantum Computing*. They are the two weight types at maximum weight $5/46$ that are excluded by geometry, the case $m\le3/28$, the bound $1291/1510$ for ten labels, and the statement that at most five shores cover the labels when $R>7/8$. The setting is that of the [README](README.md). Everything below is a written proof. The program [contact-comparisons.py](contact-comparisons.py) recomputes the finite data.

## 1. Directed errors

For $i\ne j$ put $e_{ij}=1-s_i\cdot(y_i-y_j)$. Since $s_i\cdot(y_i-y_j)\le\lVert y_i-y_j\rVert_1\le1$, we have $e_{ij}\ge0$. The balance $\sum_i\alpha_is_i=0$ and $s_i\cdot y_i=R$ give

$$\sum_{i\ne j}\alpha_ie_{ij}=1-\alpha_j-R. \qquad (1)$$

Two consequences are used throughout. Adding $e_{ij}$ and $e_{ji}$ leaves only the coordinates in which $i$ and $j$ have opposite signs. If $o_{ij}$ is the part of $\lVert y_i-y_j\rVert_1$ in those coordinates, then

$$o_{ij}=1-\tfrac12(e_{ij}+e_{ji}). \qquad (2)$$

In a coordinate where $i$ and $j$ have the same sign, $\lvert y_{ik}-y_{jk}\rvert-s_{ik}(y_{ik}-y_{jk})=2(\lvert y_{jk}\rvert-\lvert y_{ik}\rvert)_+$. Hence

$$e_{ij}\ge2\sum_{k:s_{ik}=s_{jk}}(\lvert y_{jk}\rvert-\lvert y_{ik}\rvert)_+ . \qquad (3)$$

## 2. Comparison of two groups

Let $T$ and $L$ be disjoint groups of labels and write $E_{XY}=\sum_{i\in X,\,j\in Y,\,i\ne j}e_{ij}$. In one coordinate let $T$ have $p$ labels on one side and $q$ on the other with $p\ge q>0$, and let $L$ have $r$ and $s$ labels on these sides. Let $a,b$ be the mean coordinates of the two parts of $T$ and $c,f$ those of $L$, with the sign of the coordinate chosen so that $a\ge0\ge b$. By the triangle inequality the distances between $T$ and $L$ in this coordinate add up to at least

$$ps(a-f)+qr(c-b)+qs\lvert f-b\rvert+pr\lvert a-c\rvert\ \ge\ (ps+qr)(a-b)-(p-q)s\,(f-b)_+ . \qquad (4)$$

For the inequality use $pr\lvert a-c\rvert\ge qr(a-c)$ and treat $f\ge b$ and $f<b$ separately. The distances inside $T$ between opposite signs add up to $I=pq(a-b)$. By convexity and (3), $2qs(f-b)_+$ is at most the contribution of this coordinate to $E_{LT}$. Coordinates in which $T$ has a constant sign contribute at least zero to the left side and nothing to $I$. Summing over all coordinates and using (2), we obtain for every $\rho\ge0$ with $\rho\le(ps+qr)/(pq)$ in all coordinates

$$\lvert T\rvert\lvert L\rvert\ \ge\ \rho\Bigl[\tbinom{\lvert T\rvert}2-\tfrac12E_{TT}\Bigr]-\max\frac{p-q}{2q}\,E_{LT}. \qquad (5)$$

If all labels of $T$ have weight $m$ and all labels of $L$ have weight $w$, then (1) gives the budget

$$mE_{TT}+wE_{LT}\le\lvert T\rvert(1-m-R). \qquad (6)$$

## 3. Covers by five shores with $m\le3/28$

Let $m\le3/28$, let the selected shores cover all eleven labels, and put $e=25/28-R$. The deficits $d_i=3-28\alpha_i\ge0$ have total $33-28=5$ and add up to one on every shore. Coverage gives $d_i\le1$.

Suppose five selected shores already cover all labels. Their deficits add up to five, so every label contained in two of them has deficit zero. Counted with multiplicity the five shores have $25$ entries, fourteen more than the labels, and a label accounts for at most four of the extra ones. At least four labels therefore have deficit zero. The labels with positive deficit split into five disjoint groups of deficit one, one for each shore. Their sizes add up to five, six or seven.

- *Sizes $1,1,1,1,1$.* Six labels have deficit zero and five have deficit one.
- *Sizes $2,1,1,1,1$ and $3,1,1,1,1$.* A selected shore contains either one label of deficit one or the whole fifth group, since the deficits of the fifth group add up to one. Moving its deficit to one of its labels keeps the sum on every selected shore. The new positive weights $(3-d_i)/28$ still balance the signs, so they give a certificate for the same cloud, now of the first kind.
- *Sizes $2,2,1,1,1$.* The four labels with fractional deficits have total two. A selected shore that contains any of them contains exactly two, because three would leave a fourth with deficit at least one. Join these pairs by edges. The two groups form a perfect matching of this graph. If the graph is bipartite, set the deficits to zero and one on the two sides of every component. The matching makes the sides equal in size, the total stays two, and we return to the first kind. Otherwise the graph contains a triangle, on which all deficits are $1/2$. The matching connects the fourth label to the triangle, so its deficit is $1/2$ as well.

Thus the cloud has a certificate with weights $(3^6,2^5)/28$ or $(6^4,5^4,4^3)/56$. Take $T$ as the labels of weight $3/28$ and $L$ as the lightest labels. Then $1-m-R=e$ in (6).

- For $(3^6,2^5)/28$ every shore contains four heavy labels and one light label, so $(p,q,r,s)=(4,2,1,4)$. Inequality (5) with $\rho=9/4$ and (6) give $30\ge\frac{135}4-\frac98E_{TT}-\frac12E_{LT}\ge\frac{135}4-63e$.
- For $(6^4,5^4,4^3)/56$ a shore contains three heavy labels and no light one, with $(p,q,r,s)=(3,1,0,3)$, or all four heavy labels. Inequality (5) with $\rho=3$ and (6) give $12\ge18-\frac32E_{TT}-E_{LT}\ge18-56e$.

Both fail for $R>7/8$, where $e<1/56$.

## 4. Minimal covers by six shores with $m\le3/28$

Keep the deficits of section 3 and suppose that no five selected shores cover all labels. By section 7, step 1, six shores do. Let $C$ be the set of labels contained in at least two of the six. Every one of the six has a private label, which lies in no other. If $\lvert C\rvert\le3$, every shore would have two private labels, twelve in total. Hence $C$ has four or five elements. For a set $X$ of labels write $d(X)$ for its total deficit.

*Four common labels.* Then there are seven private labels. Five of the shores have one private label and contain $C$. The sixth has two private labels $a,z$ and misses one $c\in C$. Put $v=1-d(C)$, the deficit of the private label of each ordinary shore. Then $d_a+d_z=v+d_c$, and the total is $5=1+5v+d_c\le2+4v$, so $v\ge3/4$. We may assume $d_a\ge3/8>1-v$. Take $T=C\cup\{z\}$, so $d(T)\le2$. The labels outside $T$ are $a$ and the five ordinary private labels. No selected shore contains two of them. If it contained $a$ and an ordinary private label, its deficit would exceed one. If it contained the private labels of two ordinary shores, it could replace these two shores, since the remaining ordinary shores contain $C$, and five shores would cover. Hence every selected shore misses at most one label of $T$.

*Five common labels.* Every one of the six shores has one private label and misses one label of $C$. If no selected shore contains two private labels, take $T=C$. Every selected shore then misses at most one label of $T$. One of the six shores contains $C$ except for one label, which lies in another shore, so $d(T)\le2$. Suppose instead that a selected shore $S$ contains the private labels $i,j$ of two of the shores. The other four cannot cover $C$ together with $S$, so all of them miss the same label $b\in C\setminus S$, and $b$ lies in exactly the shores of $i$ and $j$. The six shores miss six labels of $C$ in total, four of them $b$, so any other label of $C$ is missed at most twice. If a selected shore contained another pair of private labels, the same argument would give a label of $C$ missed by the four shores of the other private labels. At least two of these four miss only $b$, and at least one of them contains $b$. The pair $\{i,j\}$ is therefore the only pair of private labels that occurs in a selected shore, and such a shore does not contain $b$. Take $T=C\setminus\{b\}$. It has four labels and lies in a shore, so $d(T)\le1$. The labels outside $T$ are $b$ and the private labels, and a selected shore contains at most two of them. Hence it misses at most one label of $T$.

In both cases put $t=\lvert T\rvert$ and let $L$ be the complement of $T$. In a coordinate where $T$ has both signs we have $(p,q,r,s)=(t-1,1,6-t,5)$, so $\rho=(4t+1)/(t-1)$. All weights are at least $1/14$. By (1) the errors directed at $T$ satisfy $E_{TT}+E_{LT}\le14\sum_{j\in T}(d_j/28+e)=2\Lambda$ with

$$\Lambda\le\tfrac12+35e\quad(t=5),\qquad \Lambda\le\tfrac14+28e\quad(t=4).$$

Since $\frac{p-q}{2q}=\frac{t-2}2\le\frac\rho2$, inequality (5) gives $t(11-t)\ge\rho\bigl[\binom t2-\Lambda\bigr]$. This is

$$30\ge\tfrac{399}8-\tfrac{735}4e\quad\text{or}\quad 28\ge\tfrac{391}{12}-\tfrac{476}3e .$$

It implies the weaker form on the page, $30\ge\frac{383}8-\frac{1295}4e$ or $28\ge\frac{191}6-\frac{728}3e$, which subtracts a further $(t-1)\Lambda$ on the right. All of them fail for $R>8/9$, where $e<1/252$.

The enumeration of [cut-certificates.md](cut-certificates.md) gives an independent check. Exactly four weight types with $m\le3/28$ have shores of rank eleven, namely $(4^5,3^6)/38$, $(7^4,6^3,5^4)/66$, $(3^6,2^5)/28$ and $(6^4,5^4,4^3)/56$. Their cut certificates in the program give $R\le5/6$.

## 5. The two weight types at $5/46$

Let $m=5/46$ and $\delta=41/46-R$.

*Weights $(5^4,4^5,3^2)/46$.* In every coordinate that splits the four heavy labels, $(p,q,r,s)=(3,1,0,2)$. With $\rho=2$, (5) gives $8\ge12-E_{TT}-E_{LT}$. Hence $E_{TT}+E_{LT}\ge4$. The budget (6) is $5E_{TT}+3E_{LT}\le184\delta$, so $12\le3(E_{TT}+E_{LT})\le184\delta$ and $\delta\ge3/46$.

*Weights $(5^5,4^3,3^3)/46$.* A shore contains either four heavy labels and one light label, or three heavy labels and no light one. Call the coordinates of the first kind U. There $(p,q,r,s)=(4,1,1,2)$, and otherwise $(3,2,0,3)$. Use the ratio $9/4$ in the coordinates U and $3/2$ in the others. Then

$$15\ge\tfrac32\bigl(10-\tfrac12E_{TT}\bigr)+\tfrac34\sum_{\mathrm U}I-\tfrac32E_{LT}. \qquad (7)$$

In each coordinate move the heavy points of one sign to the value among them that is closest to zero. By (3) the point $y_j$ moves by at most $\frac12\sum_{i\in T}e_{ij}\le\delta/(2m)$ in total. The rounded points have two values in each coordinate, whose distance we call the width. Let $h_i$ be the total width of the coordinates U whose negative heavy label is $i$, let $g_{ij}$ be the total width of the other coordinates with negative heavy labels $i,j$, and put $H=\sum_ih_i$. Rounding does not increase distances between opposite signs, so $\sum_{\mathrm U}I\ge4H$, and (7) with (6) gives

$$3H\le\tfrac34E_{TT}+\tfrac32E_{LT}\le115\delta .$$

The rounded distances are $d_{ij}=h_i+h_j+v_i+v_j-2g_{ij}$ with $v_i=\sum_{k\ne i}g_{ik}$. They satisfy $1-2\delta/m\le d_{ij}\le1$ by (2) and the bound on the moves, because every $e_{ij}$ is at most $\delta/m$. With $D_i=\sum_{k\ne i}d_{ik}$ and $D_*=\sum_{i<j}d_{ij}$ we get

$$2g_{ij}=D_i+D_j-\tfrac23D_*-d_{ij}-2(h_i+h_j)+\tfrac23H .$$

Each light label lies in a shore of the first kind, and such a shore contains only one of them. At least three coordinates are of kind U and at most seven remain for the ten pairs $\{i,j\}$, so $g_{ij}=0$ for some pair. In the first four terms seven distances have coefficient $\frac13$ and three have $-\frac23$, so these terms are at least $\frac13-\frac{14\delta}{3m}$. With $h_i+h_j\le H$ this gives $H\ge\frac14-\frac{7\delta}{2m}$. Combined with $3H\le115\delta$ it yields $\delta\ge15/4232$.

Both lower bounds exceed $1/414=41/46-8/9$. Hence neither type allows $R>8/9$.

## 6. Ten labels, five of each sign in every coordinate

**Theorem.** If ten contact labels have five signs of each kind in every coordinate, then $R\le1291/1510$.

Decompose every coordinate into layers. For a threshold on one side of zero, the layer is the set of labels beyond the threshold, and its width is the length of the interval of thresholds. Write $\int$ for the sum over all layers weighted by width. A layer with $b$ labels lies in one side, so $1\le b\le5$. Put $t=b(10-b)$ and let $p$ be the parity of $b$. If $d_{ij}$ are the distances and $\Sigma=\sum_{i<j}d_{ij}$, then $\int b=10R$ and $\int t=\Sigma\le45$.

Let $v_k$ be the sign vector of coordinate $k$, which has sum zero, and let $E_k=\sum(1-d_{ij})$ over the $25$ pairs with opposite signs in coordinate $k$. Expanding $-\sum_{i<j}v_{ik}v_{jk}d_{ij}$ in two ways gives

$$50-2E_k-\Sigma=\int\Bigl(\sum_{i\in\text{layer}}v_{ik}\Bigr)^2. \qquad (8)$$

The square is $b^2$ on the layers of coordinate $k$ itself and at least $p$ on the others. Let $\sigma$ be the least number of coordinates in which some pair has opposite signs, and fix a pair $i,j$ that attains it. In the sum of (8) over $k$ every pair is counted at least $\sigma$ times in $\sum_kE_k$. Hence

$$\int\bigl[(10-2\sigma)t+b^2+9p\bigr]\le500-90\sigma . \qquad (9)$$

For a layer let $x$ be the number of labels among $i,j$ in it, let $q=1$ if $x=1$ and $q=0$ otherwise, and let $c=1$ if its coordinate separates $i$ and $j$ and $c=0$ otherwise. The layer separates $X=x(8-b+x)+(2-x)(b-x)$ of the sixteen pairs that join $i,j$ to the other labels, so $\int X\le16$. For the $\sigma$ coordinates that separate $i$ and $j$ we have $E_k\ge1-d_{ij}$ and $d_{ij}=\int q$. Adding (8) over them gives $\int K\le48\sigma$ with $K=\sigma(t+p)+c(b^2-p)-2\sigma q$.

*Case $\sigma\le2$.* Every layer satisfies $5[(12-\sigma)X+K]\ge(120+16\sigma)b$. Integration gives $R\le\frac{12+2\sigma}{15+2\sigma}\le\frac{16}{19}$.

*Case $\sigma\ge4$.* Counting every pair four times in (9) gives $\int(2t+b^2+9p)\le140$. Every layer satisfies $104b\le4t+5(2t+b^2+9p)$, so $1040R\le180+700$ and $R\le\frac{11}{13}$.

*Case $\sigma=3$.* Let $g_k$ be the total width of the layers with five labels in coordinate $k$, let $W=\sum_kg_k$, and let $U$ be the total width of all other layers. For the three coordinates that separate $i$ and $j$ let $G$ be the sum and $M$ the maximum of $g_k$. A layer with five labels is a whole side, so for any other label $a$ these layers contribute $\pm g_{k_1}\pm g_{k_2}\pm g_{k_3}$ to $d_{ia}-d_{ja}$, and coordinates in which $i$ and $j$ agree contribute nothing. The absolute value of the signed sum is $G$ or $\lvert G-2g_k\rvert$ for some $k$, hence at least $G-2M$. The other layers contribute at most $U$. As $2-d_{ia}-d_{ja}\ge\lvert d_{ia}-d_{ja}\rvert$, summing over the eight labels $a$ gives

$$16-\int X\ge8(G-2M-U).$$

In (8) for the coordinate that attains $M$, use the lower bound one on all layers with five labels and $25$ on those of this coordinate. This gives $24M\le48+2d_{ij}-\Sigma-W$. Eliminating $M$ and multiplying by three yields $\int\mathcal L\le144$ with

$$\mathcal L=3X+24c[b=5]-4q+2(t+[b=5])-24[b<5].$$

Moreover (9) reads $\int B\le230$ with $B=4t+b^2+9p$. Every layer satisfies $302b\le14X+9B+2\mathcal L$, so $3020R\le14\cdot16+9\cdot230+2\cdot144=2582$ and $R\le\frac{1291}{1510}$.

The largest of the three bounds is $1291/1510<6/7$. If one of eleven labels lies in no five-label shore, it lies in the larger side in every coordinate. Deleting it leaves five labels on each side, so equal weights balance the remaining signs, the origin remains optimal, and the bound applies. The layer inequalities are finite statements about $(b,x,c)$. The program checks them by listing all subsets of all five-label sides.

## 7. At most five shores cover when $R>7/8$

**Theorem.** Let $R>7/8$ and let the ten selected shores cover all eleven labels. Then some five of them cover all labels.

Put $u=1-R<1/8$. By (1), $\alpha_i\le u<1/8$ for every $i$.

*Step 1: six shores suffice.* Two of the selected shores cover at least seven labels. Suppose not. Then any two different shores $S_1,S_2$ share four labels. Some label lies outside $S_1$, hence there are two different shores, with intersection $C$ of size four and union $U$ of size six. A shore $S$ not contained in $U$ shares four labels with each of $S_1$ and $S_2$ and at most four with $U$, so $S\cap U=C$. Such a shore exists because eleven labels are covered. A shore contained in $U$ shares four labels with $S$. They lie in $S\cap U=C$. Thus every shore contains the four labels of $C$. Their columns agree in all ten coordinates, against the rank condition. Now take two shores covering seven labels and one more shore for each of the at most four labels left.

*Step 2: a comparison of weights.* Let $T$ and $L$ be disjoint sets of labels with weights $A$ and $W$. Consider a side of a coordinate that contains weight $a$ of $T$ and weight $c$ of $L$, and a layer in it with weight $v$ of $T$ and $w$ of $L$. Put

$$X=vW+w(A-2v),\qquad Y=v(A-a-c+w).$$

The layer separates pairs of $T\times L$ of total weight $X$, so $\int X\le AW$. We claim $\int Y\ge\frac12A(A-u)$. Multiply (1), written as $\sum_i\alpha_i(1-s_i\cdot(y_i-y_j))=u$ with the term $i=j$ included, by $\alpha_j$ and sum over $j\in T$. Keep the terms with $i\in T$ or $i\in L$. The layer contributes $2v(A-a)$ to $\sum_{i,j\in T}\alpha_i\alpha_js_i\cdot(y_i-y_j)$. For $i\in L$ and $j\in T$, $1-s_i\cdot(y_i-y_j)\ge d_{ij}-s_i\cdot(y_i-y_j)$, to which the layer contributes $2$ if $j$ is in it and $i$ is on the same side outside it, and nothing otherwise. The total is $2v(c-w)$. Hence $Au\ge A^2-\int2v(A-a)+\int2v(c-w)$, which is the claim. It follows that

$$X\ge\rho Y\text{ on all layers},\ \rho\ge0\quad\Longrightarrow\quad W\ge\tfrac12\rho(A-u). \qquad (10)$$

For fixed $a,c$ the difference $X-\rho Y$ is affine in $v$ and in $w$, so it suffices to test the corners of $0\le v\le a$, $0\le w\le c$. For $v=0$ it is nonnegative. If $L$ is the complement of $T$, then $c=\frac12-a$, and the corners $(a,0)$ and $(a,c)$ require

$$W\ge\rho\bigl(A-\tfrac12\bigr),\qquad \tfrac12A-2a(A-a)\ge\rho a(A-a). \qquad (11)$$

If every side contains at most one label of $T$ or all but at most one, and the weight of each is at most $x\le A/2$, then $a(A-a)\le x(A-x)$, and the second condition holds for $\rho\le\frac{A}{2x(A-x)}-2$.

*Step 3: private labels.* Suppose that no five selected shores cover, and take six that do. As in section 4, the set $C$ of labels in at least two of the six has four or five elements.

*Step 4: $\lvert C\rvert=4$.* Five of the shores consist of $C$ and one private label, all with the same weight $p=\frac12-\alpha(C)$. The sixth has two private labels and misses one $h\in C$. Adding all weights gives $5p+\alpha_h=\frac12$, so $\frac3{40}<p<\frac1{10}$. No selected shore contains two of the five private labels, because it could replace their two shores. Take these five labels as $T$, so $A=5p<\frac12$, $W=1-A$ and $x=p$. The first condition in (11) holds. The second allows $\rho=\frac5{8p}-2>0$. But then

$$\tfrac12\rho(A-u)-W=\tfrac9{16}+u-\tfrac{5u}{16p}>\tfrac9{16}-\tfrac{19u}6>\tfrac16>0,$$

against (10).

*Step 5: $\lvert C\rvert=5$ and no selected shore contains two private labels.* Let $T$ be the six private labels and $A$ their weight. The private label of a shore that misses $b\in C$ has weight $\frac12-\alpha(C)+\alpha_b=A-\frac12+\alpha_b$. Adding the six equations gives $A<6(A-\frac12)+\frac68$, hence $A>\frac9{20}$. Also $A<\frac68$. Take $x=\frac18$ and let $\rho$ be the smaller of $\frac A{2x(A-x)}-2$ and, if $A>\frac12$, $\frac W{A-1/2}$. For the first value

$$\tfrac12\rho(A-u)-W=\frac{2A(A-u)}{A-1/8}+u-1\ge2A-\tfrac78>\tfrac1{40},$$

because the left side decreases in $u$. For the second value it equals $W\frac{1-A-u}{2A-1}>0$. Both contradict (10).

*Step 6: $\lvert C\rvert=5$ and a selected shore $S$ contains the private labels $i,j$ of two shores.* As in section 4, the other four shores all miss the same $b\in C\setminus S$. With $H=C\setminus\{b\}$ each of them is $H$ and a private label. Let $T$ be these four private labels. They have the same weight $p=\frac12-\alpha(H)$. No selected shore contains a label $f$ of $T$ together with another private label $g$. Otherwise, by the same argument, the four shores of the other private labels would all miss one label of $C$ that lies in the shores of $f$ and $g$ only. It is not $b$, which is missing from the shore of $f$, and every label of $H$ lies in four shores. Nor does a selected shore $S'$ contain $f$ and $b$, because $S'$, $S$ and the three other shores with $H$ would cover all labels. Hence the only selected shore that contains $f$ is $H\cup\{f\}$.

Take $L=H$, so $A=4p$ and $W=\frac12-p$. The sides have $(a,c)=(p,W)$ or $(3p,0)$ for the four shores of $T$, and $a=0$ or $a=A$ otherwise. Put $\rho=W/p$. For $(p,W)$ the corner $(p,0)$ requires $W\ge2p$, that is $p\le\frac16$, and the corner $(p,W)$ gives equality. For $(3p,0)$ there is equality too. For $a=0$ there is nothing to check, and for $a=A$ we have $Y\le0\le X$. Now (10) gives $W\ge\frac W{2p}(4p-u)$, so $p\le\frac u2<\frac1{16}$.

It remains to show $p>\frac1{16}$. The other six selected shores contain no label of $T$, so they consist of labels of $H$ and of $Q=\{i,j,b\}$. None contains all of $Q$, since together with the four shores of $T$ it would cover. If one of them contains a single $q\in Q$, it contains $H$, so $\alpha_q=p$. The weight of $Q$ is $\frac12-3p$, and its other two labels have weight below $\frac18$ each, so $p>\frac1{16}$. If all six contain two labels of $Q$ and three of $H$, the equations $p+4h=\frac12$, $3h+2q=\frac12$ and $4p+4h+3q=1$ have the solution $h=\frac7{66}$, $q=\frac6{66}$, $p=\frac5{66}$, constant on $T$, $H$ and $Q$. By the rank condition the weights are determined by the shores, so this is the actual solution, and $p=\frac5{66}>\frac1{16}$. This contradiction completes the proof.

## What the program checks

The program lists the patterns $(p,q,r,s)$ of the four weight types from their shores and recomputes the constants of sections 3 to 5, including the elimination identity on a basis of its fifteen variables. It verifies the cut certificates of the four weight types with $m\le3/28$, all layer inequalities of section 6 by enumeration, and the corner values and final constants of section 7. The arguments themselves are written proofs, not a Lean verification.
