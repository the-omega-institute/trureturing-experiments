# Six free clocks on 64 addresses: how many readings may be wrong

Section 38.18.4 reads 64 addresses with six prime clocks and asks when two candidate routes can be told apart although some readings are wrong or missing. This note proves the values of $\rho_q$, the thresholds for the reflected route at a right angle, and the two threshold curves for $q=14$ and $q=15$. The finite parts are exact calculations in `orthogonal-clock-rows.cpp` and `orthogonal-clock-fits.py`.

## 1. The problem

An address is $h=(l,r)$ with $l,r\in\{0,1\}^3$, and $b(h)=l\cdot r\bmod2$. If $b=1$ the report shows the doubled direction of the transported line, which differs by $d$ turns between the two routes, $0<d\le\frac12$. If $b=0$ it shows the common reference line. The six clock phases and the mounting angle are fitted freely for each route. So the difference of the predictions of the two routes at $h$ is $L(h)-d\,b(h)$ modulo 1, where $L$ is a free real affine function of the six bits.

Up to $f$ readings of each candidate are replaced, and $e$ known positions are erased. Put $q=2f+e$. The two routes can produce the same table with reports of half-width $x$ if and only if there are $L$ and at least $64-q$ addresses with
$$\|L(h)-d\,b(h)\|\le2x,$$
where $\|\cdot\|$ is the distance to the nearest integer. The erased positions may be chosen freely.

For small $d$ integers play no role. The section shows that for $d<\frac1{14}$ and $q\le27$ the least $2x$ is $d\rho_q$ with
$$\rho_q=\min_{|S|=64-q}\ \min_L\ \max_{h\in S}|b(h)-L(h)|.$$
The equally oriented waist routes have $d=0.03464398951\ldots$

## 2. The numbers $\rho_q$

**Theorem 1.** $\rho_q=\frac12$ for $q\le15$. For $q=16,17,18,19$ it is $\frac7{16},\frac37,\frac5{12},\frac25$. It is $\frac13$ for $q=20,21$ and $\frac14$ for $22\le q\le27$.

*Upper bounds.* The constant $\frac12$ has the error $\frac12$ everywhere. The other values are attained by $L(h)=c+\sum_iu_i(l_i+r_i)$:

| $q$ | $c$ | $u$ | addresses with error at most $\rho_q$ |
| --- | --- | --- | ---: |
| 16 | $-7/16$ | $(1,2,4)/8$ | 48 |
| 17 | $-3/7$ | $(1,2,3)/7$ | 47 |
| 18 | $-1/4$ | $(-1,2,2)/6$ | 46 |
| 19 | $-2/5$ | $(1,1,2)/5$ | 45 |
| 20, 21 | $0$ | $(-1,1,1)/3$ | 44 |
| 22 to 27 | $-1/4$ | $(-1,1,1)/2$ | 42 |

*Lower bounds.* Let $S$ be a set of addresses on which some $L=t+u\cdot l+v\cdot r$ has an error less than $\rho$. In the row $r$ the eight numbers $b(l,r)-u\cdot l$ that belong to $S$ lie in an open window of length $2\rho$. So $|S|\le R(u)$, where $R(u)$ adds up over the eight rows the largest number of these points in one such window. The same holds for the columns with $v$.

The value of $R$ depends only on the position of $u$ relative to the planes $n\cdot u=c$ with $n\in\{-1,0,1\}^3\setminus\{0\}$ and $c\in\{\pm2\rho,\ 1\pm2\rho,\ -1\pm2\rho\}$. The conditions are open, so the maximum is taken inside a cell. Each cell has a vertex, where three planes meet. The programs visit all vertices and all cells around them. The result is:

| $q$ | $2\rho$ | largest $R$ | needed $64-q$ |
| --- | --- | ---: | ---: |
| 15 | $1$ | 48 | 49 |
| 16 | $7/8$ | 47 | 48 |
| 17 | $6/7$ | 47 | 47 |
| 18 | $5/6$ | 46 | 46 |
| 19 | $4/5$ | 46 | 45 |
| 21 | $2/3$ | 43 | 43 |
| 27 | $1/2$ | 36 | 37 |

This proves the cases $q=15,16,27$. For the other four values the program lists all sets of $64-q$ addresses that fit into the rows for some $u$ and into the columns for some $v$. For $q=17$ and $q=21$ there is none. For $q=18$ there is one, for $q=19$ there are 46. For each of them it finds rational weights $\lambda_h$ on the set with
$$\sum\lambda_h=0,\qquad\sum\lambda_hh=0,\qquad\sum\lambda_hb(h)\ge\rho\sum|\lambda_h|>0.$$
The left side of the last formula equals $\sum\lambda_h(b(h)-L(h))$, so an error less than $\rho$ is impossible. The remaining $q$ follow because $\rho_q$ does not increase with $q$. $\square$

## 3. The reflected route

If one route is reflected, the oriented areas have opposite signs and $d=\frac12$. The section also considers all $d\in(0,\frac12]$. Let $x_q(d)$ be the critical half-width of one report.

**Theorem 2.** For $d=\frac12$ the critical half-width is $\frac18$ for $q\le13$, $\frac7{64}$ for $q=14$, $\frac1{10}$ for $q=15$, $\frac1{16}$ for $16\le q\le27$ and $0$ for $q\ge28$. For $0<d\le\frac12$
$$x_q(d)=\tfrac d4\ (q\le13),\qquad x_{14}(d)=\min\Bigl\{\tfrac d4,\tfrac{1+5d}{32}\Bigr\},\qquad x_{15}(d)=\min\Bigl\{\tfrac d4,\tfrac{1+2d}{20}\Bigr\}.$$

*Upper bounds.* The constant $L=\frac d2$ has the error $\frac d2$. For $\frac13\le d\le\frac12$ use equal slopes on both sides:

- $q=14$: slopes $\frac{5+d}8,\frac{5+d}8,\frac{1+d}2$ and offset $\frac{9-3d}{16}$ with the error $\frac{1+5d}{16}$,
- $q=15$: slopes $\frac{3+d}5,\frac{3+d}5,\frac{2+4d}5$ and offset $\frac{7-6d}{10}$ with the error $\frac{1+2d}{10}$.

At $d=\frac13$ and $d=\frac12$ the same 50, respectively 49, addresses satisfy the bound with the same nearest integers. All terms are linear in $d$, so this holds between the two values as well. For $d=\frac12$ and $q=16$ all slopes $\frac14$ and the offset $\frac58$ give the error $\frac18$ on 48 addresses. For $q\ge28$ remove the 28 addresses with $b=1$.

*Lower bounds by rows.* Let the error be less than $\varepsilon\le\frac14$. Now the points $d\,b(l,r)-u\cdot l$ of a row lie in an open arc of length $2\varepsilon$ of the circle. The relevant planes are $n\cdot u\equiv\pm2\varepsilon,\ \pm d\pm2\varepsilon$ modulo 1. If $2\varepsilon$ is a linear function of $d$, the arrangement of these planes changes its type only at values of $d$ where a minimal dependent family of at most four planes has a common point. These are finitely many rational numbers. The program tests one value in each interval between them. That is enough: an open condition that holds at a boundary value also holds next to it. The largest row sums are:

| range of $d$ | length $2\varepsilon$ | intervals | largest sum |
| --- | --- | ---: | ---: |
| $0<d\le\frac13$ | $d$ | 42 | 48 |
| $\frac13\le d\le\frac12$ | $d$ | 22 | 50 |
| $\frac13\le d\le\frac12$ | $(1+2d)/5$ | 40 | 48 |
| $d=\frac12$ | $\frac14$ | 1 | 36 |

The first line proves $x_q=\frac d4$ for $q\le15$ and $d\le\frac13$. The second proves it for $q\le13$, the third gives $x_{15}$, and the last one gives the value for $16\le q\le27$ at $d=\frac12$.

*The case $q=14$, $d\ge\frac13$.* Suppose 50 addresses have an error less than $\varepsilon=\frac{1+5d}{16}\le\frac d2$. Then, modulo 1, $L(h)-\frac d2$ lies in $(-\frac12,0)$ if $b(h)=0$ and in $(0,\frac12)$ if $b(h)=1$. These conditions no longer contain $d$. They say that $\frac12b(h)-L(h)+\frac d2$ lies in the open half circle $(0,\frac12)$. The program lists all sets of 50 addresses that satisfy them by rows for some $u$ and by columns for some $v$. There are 672. The 48 symmetries that permute the three places and exchange $l_i$ with $r_i$ preserve $b$ and leave 60 classes. For each representative the rows and columns determine the nearest integers $n(h)$ up to an integer affine function. There are 120 possibilities in total. For each of them there are rational weights with $\sum\lambda_h=0$, $\sum\lambda_hh=0$ and
$$\sum\lambda_h\bigl(d\,b(h)-n(h)\bigr)\ge\tfrac{1+5d}{16}\sum|\lambda_h|>0$$
at $d=\frac13$ and $d=\frac12$, hence for all $d$ between them. The left side equals $\sum\lambda_h(d\,b(h)-n(h)-L(h))$, so an error less than $\varepsilon$ is impossible. $\square$

At $d=\frac12$ itself the arc length $\frac7{16}$ leaves 96 of the 672 sets. A translation $h\mapsto h+a$ changes $b$ by an affine function modulo 2, which the clock phases absorb at $d=\frac12$. With these translations the 96 sets form one orbit.

First posted as discussion comments on the book repository.
