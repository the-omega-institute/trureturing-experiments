# Intensities at a few prime addresses: heights, directions and routes

Section 38.18.4 reads only intensities. The zeros number 270 to 649 of the zeta function drive the six clocks, the directions of the clocks are unknown, and two mirror routes have to be told apart. This note proves the statements about one calibrated reading, about four addresses with an unknown mounting angle, about erasures and errors, and about the high window. The programs are `four-address-intensities.py` and `four-address-scalar.py`. They use interval arithmetic for the zeros.

## 1. Notation

The bits $h_1,\dots,h_6$ of an address belong to the primes $2,3,5,7,11,13$, and $b(h)=h_1h_4+h_2h_5+h_3h_6\bmod2$. A candidate consists of a pair $270\le i<j\le649$ with $g=\gamma_j-\gamma_i$, of signs $s_k=\pm1$ up to a common change, and of a route $\lambda\in\{0,1\}$. There are $72010\cdot32\cdot2=4608640$ candidates. Phases are measured in turns:
$$\phi_h=\frac g\pi\sum_kh_ks_k\log p_k+\frac{\lambda b(h)}2,\qquad\text{reading } \sin^2\pi(t+\phi_h).$$

**Known mounting.** Let $t=0$ and $h=30030$. All 4608640 readings are different, and the smallest difference is $1.68435699248\ldots\cdot10^{-14}$. For the proof the phases are rounded to multiples of $2^{-58}$ and folded to $[0,\frac12]$. There $\sin^2\pi x$ is increasing, so only neighbours matter. All neighbours differ by more than the rounding error. The formula $\sin\pi(x+y)\sin\pi(y-x)$ for the difference of two readings leaves two pairs of neighbours, which are evaluated with intervals.

## 2. Unknown mounting

Now each candidate may choose its own $t$.

**Lemma.** Let $\phi,\psi$ be the phases of two candidates, $D_h=\phi_h-\psi_h$ and $S_h=\phi_h+\psi_h$. They have equal readings on a set $M$ for suitable mountings if and only if there are $A,B$ such that $D_h=A$ or $S_h=B$ modulo 1 for every $h\in M$.

*Proof.* $\sin^2\pi x=\sin^2\pi y$ means $x=\pm y$ modulo 1. Take $A=u-t$ and $B=-u-t$ for the mountings $t,u$. Conversely these two equations always have a solution. $\square$

The program supplies two facts with interval arithmetic. First, for each of the 63 non-empty sets of clocks, the signed sums of all pairs $(i,j)$ and all directions, taken modulo half a turn and up to sign, differ from each other by at least $4974\cdot2^{-58}$. Second, no signed sum for a single pair $(i,j)$ is closer than $2259392162\cdot2^{-58}$ to a multiple of a quarter turn.

*Different pairs of zeros.* $D_h=D_k$ or $S_h=S_k$ with $h\ne k$ would give two equal folded sums on the set of bits where $h$ and $k$ differ. So at most two readings are equal.

*Equal pairs of zeros.* Let the directions differ exactly on the set $C$ of clocks. By the second fact, $D_h=D_k$ holds if and only if $h$ and $k$ agree on $C$, and $S_h=S_k$ if and only if they agree outside $C$. If the routes differ, both conditions also require $b(h)=b(k)$.

**Proposition 1.** A set of four addresses identifies every candidate if and only if each bit is 1 at exactly two of them and each value of $b$ occurs twice. There are 696 such sets, for example $30,42,715,1001$. Three addresses are never enough.

*Proof.* Among three addresses two agree in some bit $k$, because three words cannot be pairwise complementary. Reverse only the clock $k$. These two are covered by $D$, the third by $S$. The same works for four addresses if three of them agree in one bit. If $b$ has the same value on three of them, change only the route. So the conditions are necessary.

Let them be satisfied and let $C$ be a proper non-empty subset. Three of the four words agree in no bit, so no class contains three of them. If each class contains two, the first pair agrees on $C$ and the second pair agrees outside $C$. In a bit of $C$ the first pair agrees, so the second pair has the opposite value twice and also agrees there. Then the second pair agrees everywhere, a contradiction. If $C$ is empty or everything, the routes differ, and each class is contained in one value of $b$. The conditions $D_h=A$, $S_h=B$ then cover at most $2+1$ addresses, because the $S$-class is a single address. $\square$

**Proposition 2.** With all 64 addresses the candidates remain identifiable after any 26 erasures, and some 27 erasures destroy this. For $0\le e\le26$ the least number of installed addresses that tolerates $e$ erasures is $2e+4$.

*Proof.* The largest number of equal readings of two candidates in the full table is found from the lemma. For equal routes and $|C|=c$ it is $2^c+2^{6-c}-1\le33$. For different routes and equal directions it is $36+1$. For different routes and directions it is at most 34. So the least distance is $64-37=27$.

For the lower bound suppose that a bit $k$ has the value $v$ at $n_v$ installed addresses. Reversing only this clock gives $n_v+1$ equal readings. So $n_{1-v}-1$ erasures are enough to destroy identification, and $n_{1-v}\ge e+2$. Hence $2e+4$ addresses are necessary.

For the upper bound take $k=e+2$ complementary pairs $\{h,63-h\}$ such that $b$ takes each value $k$ times. Among the 32 complementary pairs, 16 have two values of $b$, 10 have twice the value 0 and 6 twice the value 1, so this is possible for $2\le k\le28$. If a complementary pair is covered completely, then one word has the prescribed bits on $C$ and the other one the prescribed bits outside $C$. This determines the pair. So at most $k+1$ readings are equal for different directions. For equal directions and different routes the number is also $k+1$. $\square$

**Proposition 3.** Every set of addresses that identifies all candidates still does so if each reading has an error of at most $3.6740\cdot10^{-28}$.

*Proof.* The difference of two readings is $|\sin\pi(D_h-A)|\,|\sin\pi(S_h-B)|$. Let different values in the table $D$, and in the table $S$, have a circular distance of at least $\delta$. If a difference is less than $\ell=\sin^2(\pi\delta/2)$, then $D_h$ is closer than $\delta/2$ to $A$ or $S_h$ is closer than $\delta/2$ to $B$. All $D_h$ of the first kind are equal, and all $S_h$ of the second kind are equal. So by the lemma these readings can be made exactly equal. Two reports with errors up to $\eta$ differ by at most $2\eta$. With $\delta=4974\cdot2^{-58}$ one gets $\ell/2=3.67402\ldots\cdot10^{-28}$. For equal pairs of zeros the value $\delta=2\cdot2259392162\cdot2^{-58}$ is larger. $\square$

## 3. Two routes with the same clocks, and the high window

From here on both routes have the same heights and directions. Put $x_p=2(\gamma'-\gamma)\log p/\pi$ and $S_h=\sum_kh_ks_kx_{p_k}+\frac{b(h)}2$. Let $L$ be the smallest possible value of the largest difference of the four readings when both mountings are free.

**Lemma.** Let $z_b(B)=\max|\sin\pi(S_h-B)|$ over the two addresses with role $b$. Then
$$L=\min_B\frac{z_0z_1}{\sqrt{z_0^2+z_1^2}},$$
and the minimum is attained at one of the four midpoints of the arcs between the two points of one role.

*Proof.* For the mountings $t,u$ put $A=t-u$ and $B=-t-u$. The difference of the readings is $|\sin\pi A||\sin\pi(S_h-B)|$ for $b=0$ and $|\cos\pi A||\sin\pi(S_h-B)|$ for $b=1$. For fixed $B$ the best $A$ makes the two maxima equal, which gives the formula. Its inverse square is $z_0^{-2}+z_1^{-2}$. Between two points where one of the maxima changes its address, this is a sum of two terms $\sin^{-2}\pi(B-c)$ and therefore convex in $B$. So the minimum of $L$ is taken at such a point. $\square$

Order the four addresses as $a,b\,|\,c,d$ by their role. Each of the six columns divides them into two pairs. The columns with the same division enter only through one signed sum. Denote these sums by $U_0$ for $ab|cd$, $V$ for $ac|bd$ and $W$ for $ad|bc$, and put $U=U_0+\frac12$. Up to a common translation the four values are
$$0,\quad V+W\quad|\quad U+W,\quad U+V.$$

**Proposition 4.** Let $(x_p)$ be uniformly distributed on the torus. The 696 sets belong to three types.

| type | number | four values | $\Pr(L\le x)$ for $x\downarrow0$ | largest $L$ |
| --- | ---: | --- | ---: | ---: |
| $W$ (or $V$) missing | 120 | $0,X\,\vert\,Y,Y+X$ | $\sim4x/\pi$ | $1/\sqrt3$ |
| $U_0$ missing | 60 | $0,X\,\vert\,Y,X-Y$ | $\sim8x/\pi$ | $1/2$ |
| none missing | 516 | $0,X\,\vert\,Y,Z$ | $\sim8x/\pi$ | $1/\sqrt3$ |

*Proof.* Signed sums over disjoint sets of clocks are independent and uniform. In the third type $(U,V,W)\mapsto(V+W,U+W,U+V)$ has the determinant 2 and preserves the uniform distribution. The numbers come from the program.

*Largest value.* At the midpoint of the shorter arc of one role $z_b\le1/\sqrt2$, and the other maximum is at most 1. So $L^2\le\frac13$. The values $0,\frac12\,|\,\frac14,\frac34$ give equality. In the second type both roles have the same midpoints $B_0$ and $B_0+\frac12$. There $(z_0^2,z_1^2)$ is $(u,v)$ and $(1-u,1-v)$. Hence $L^2\le\frac14\min(u+v,2-u-v)\le\frac14$, with equality for $u=v=\frac12$.

*Small values.* Let $d_b$ be the shorter distance of the two points of role $b$ and $y_b=\sin(\pi d_b/2)$. Always $z_b\ge y_b$, with equality at one midpoint, so
$$\tfrac1{\sqrt2}\min(y_0,y_1)\le L\le\min(y_0,y_1).$$
As $d_b$ is uniform on $[0,\frac12]$, $\Pr(y_b\le x)=\frac4\pi\arcsin x$ for $x\le1/\sqrt2$. Let $L\le x$ be attained at $B$. If the larger $z_b(B)$ is at least $\sqrt x$, the smaller one is at most $x/\sqrt{1-x}$, and so is its $y_b$. Otherwise both $y_b$ are less than $\sqrt x$ and one is at most $\sqrt2x$. In the last two types $y_0,y_1$ are independent. The second case has probability $O(x^{3/2})$, and the first one gives $\frac8\pi x+o(x)$. In the first type $y_0=y_1$, and in the second case all four points lie within $O(\sqrt x)$. The distance between the roles is independent of the common edge, so this again has probability $O(x^{3/2})$, and the first case gives $\frac4\pi x+o(x)$. $\square$

**High window.** Draw two zeros independently and uniformly from those with ordinates in $(T,2T]$. For a non-zero integer vector $k$ the mean of $\exp(2\pi i\sum k_px_p)$ is $|N^{-1}\sum_\gamma Y^{i\gamma}|^2$ with $Y=\prod p^{4k_p}\ne1$. By the Riemann hypothesis, which is proved, $Y^{i\gamma}=Y^\rho/\sqrt Y$. Landau's formula (E. Landau, Math. Ann. 71 (1911), 548-564)
$$\sum_{0<\gamma\le T}Y^\rho=-\frac T{2\pi}\Lambda(Y)+O(\log T)\qquad(Y>1\text{ fixed})$$
shows that the mean tends to 0. So the $x_p$ become uniformly distributed, and $L$ is continuous. The laws above are therefore the limits for $T\to\infty$.

## 4. How many functions $L$ there are, and one reading that tells them apart

**Theorem 5.** As functions of all six angles the 696 sets give 654 different functions $L$. Of these 612 belong to one set and 42 to two sets, for example to $(0,15,54,57)$ and $(6,9,48,63)$.

*Proof.* Record for each of $U_0,V,W$ its columns with their relative signs, and forget the order of $V$ and $W$. Two sets with the same record have the same $L$. Indeed, translate the first pair to $\pm\frac{V+W}2$ and the second one to $U\pm\frac{V-W}2$. A common reflection changes $U$ to $-U$, and $\frac12$ stays $\frac12$ modulo 1. The exchange of the roles together with a point reflection exchanges $V+W$ and $V-W$. The exchange of the two points of a pair changes the sign of one of them. So the signs and the order of $V,W$ do not matter. The program finds 654 records.

Different records give different functions. Let $K$ be the largest value of $L$ and
$$c(h)=\lim_{e\downarrow0}E\bigl[\cos(4\pi h\cdot x)\,\big|\,L>K-e\bigr],\qquad h\in\{-1,0,1\}^6.$$
If $h$ is not a multiple of the sign pattern inside each group, a translation that leaves the signed sums unchanged shows that the expectation is 0. Otherwise $h\cdot x=\alpha U_0+\beta V+\gamma W$ with coefficients in $\{-1,0,1\}$. At a point with $L=K=1/\sqrt3$, equality in the estimate of Proposition 4 at both midpoints of the first pair forces two pairs of antipodal points at a quarter turn. So $V+W=V-W=\frac12$ and $U$ is an odd multiple of $\frac14$, which implies $2V=2W=0$. In the type with $U_0$ missing, $K=\frac12$ forces both pairs to be antipodal, and again $2V=2W=0$. By compactness $c(h)=-1$ if $\alpha\ne0$ and $c(h)=1$ otherwise. The groups are the smallest supports with $c(h)\ne0$, and the sign of $c$ marks $U_0$. $\square$

**One common input.** Take all signs $+$ and one pair of zeros $270\le i<j\le649$. Then the 654 functions have 654 values. Among all 72010 pairs the least distance of two values is largest for $(372,552)$, where it is
$$\Delta=7.2888526960297531\ldots\cdot10^{-7}.$$
Next is $(457,597)$ with $6.785\cdot10^{-7}$. The two closest values belong to the masks $(13,30,34,49)$ and $(6,21,41,58)$. An error below $\Delta/2=3.6444263480148765\ldots\cdot10^{-7}$ of the scalar $L$ leaves all functions distinguishable, and at $\Delta/2$ the two closest ones can give the same report. The program evaluates all pairs in double precision, with errors far below $10^{-10}$, and the best pair with intervals.

## 5. An error of the height as well

Let the height difference also be uncertain by $d\le10^{-8}$ around $g_0=\gamma_{552}-\gamma_{372}$. After a common translation, $\pi S_h$ has the derivative $2\log n_h$ in $g$ up to a constant, where $n_h$ is the address. The partial derivatives of $z_0z_1/\sqrt{z_0^2+z_1^2}$ are non-negative with a sum of at most 1. So each $L$ changes by at most $d\log30030$. All gaps except the smallest one therefore remain above $7.9526\cdot10^{-7}>\Delta$. For the closest pair, interval arithmetic on the whole range shows that both functions decrease and that the upper one decreases faster. So the first common report occurs at
$$\tfrac12\bigl(L_{\rm up}(g_0+d)-L_{\rm low}(g_0-d)\bigr)\quad\text{or}\quad\tfrac12\bigl(L_{\rm up}(g_0+d)-L_{\rm low}(g_0+d)\bigr),$$
if each explanation has its own height, or if both share one. For $d=10^{-8}$ these are $3.445835544\ldots\cdot10^{-7}$ and $3.644400902\ldots\cdot10^{-7}$.

## 6. The first correction in the high window

Smooth the indicator of $E_e=\{L>K-e\}$ in each of the six angles with the Fejér weights $1-|k|/3$, $|k|\le2$. Let $P_T(e)$ be its mean over two independent zeros and $H(e)$ the measure of $E_e$. Let $J$ be the set of columns that form a group alone, with $s_j=-1$ if the group is $U_0$ and $s_j=1$ otherwise.

**Proposition 6.**
$$\lim_{e\downarrow0}\frac1{H(e)}\lim_{T\to\infty}(\log T)^2\bigl(P_T(e)-H(e)\bigr)=\frac23\sum_{j\in J}s_j\frac{(\log p_j)^2}{p_j^8}.$$
The limit is positive for 288 sets, negative for 144 and zero for 264.

*Proof.* Only finitely many frequencies $k\ne0$ occur. By Landau's formula and $N\sim\frac T{2\pi}\log T$, the mean for the frequency $k$ is $\Lambda(Y)^2/(Y\log^2T)$ up to $o(\log^{-2}T)$, where $Y$ or $1/Y$ is $\prod p^{4k_p}>1$. This vanishes in the limit unless only one $k_p$ is non-zero. If the column shares its group, integration over another column of the group gives the Fourier coefficient 0. A column can be alone only if no group is missing. Then adding $\frac12$ to $U,V,W$ preserves all differences, so the coefficients for $k=\pm1$ vanish. For $k=\pm2$ the coefficient divided by $H(e)$ tends to $s_j$ by the proof of Theorem 5. Here $Y=p^8$, and each of the two frequencies has the weight $\frac13$. $\square$

First posted as discussion comments on the book repository.
