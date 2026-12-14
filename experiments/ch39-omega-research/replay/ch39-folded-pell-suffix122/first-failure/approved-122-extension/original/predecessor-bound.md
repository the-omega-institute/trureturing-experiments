# Rooted suffix 122 first-failure bracket

The first-failure bracket is **[0.819203862, 0.8192038750]**, with width $1.3\times10^{-8}$ down from $1.75\times10^{-7}$. The new certificate covers $[0.8192037,0.819203862]$. The prior lower-band certificate starts at $0.819160$, and the existing native laboratory witness gives the upper endpoint. [Prior refinement](/tmp/ch39-8453-evidence/sshx-r542-reachable-122-and-tail-sign.pQpV5o4J/refine-122-native-boundary/boundary-refinement.md) · [Witness replay](/tmp/ch39-8453-evidence/sshx-r542-reachable-122-and-tail-sign.pQpV5o4J/refine-122-native-boundary/witness-replay.json)

Fix one retention $c$ for the whole history from native seed $(2,1,1,-2)$. The bound $|S_{\rm lab}|<2799/1000$ holds for every finite native prefix reaching quotient tag 0, including the empty prefix, and every native realization of chronological suffix 122. The suffix follows $0\to1\to5\to10$. The certificate covers real $c$ in the coefficient chart and rational retentions in the native model via integer pinch weights $(\operatorname{den}c,\operatorname{num}c)$.

## Minus trace after row 3

Let $e=(1-c)/(1+c)$, $M=3/200$, $\phi(z)=(e+z)/(1+ez)$, and $F(s)=4s/(1+s)^2$. For nonbare 31, the source of row 3 is tag 0 or 8. Their incoming rows are respectively 1 and 2, so row 3 follows a side row.

Let $\eta$ be the share after row 3, $t_0$ the minus trace there, and $y=\eta/[c^2+(1-c^2)\eta]$ the share just before row 3. Use the prior caps $L$ for the preceding side pinch squared radius and $q$ for the row-3 pinch squared radius.

$$
L=\min\left(1,\frac{1}{(1-y)/(1-e)^2+y/(1+eM)^2}\right),
\qquad q=\frac{F(L)}{1+(c^{-2}-1)\eta}.
$$

With $g_*=\phi(-M)$ and $T=(e^2+L g_*^2 y)/(1+L)$, the new constraint is

$$
\boxed{t_0\ge\frac{T^2+q(eg_*)^2\eta}{1+q}.}
$$

For the side pinch, write $s\le L$ for its squared radius and $J,G$ for its aligned minus coordinates. The invariant $t\ge0$, $|h|\le M<e$ gives $J\ge e$ and $G\ge g_*>0$. Its square preserves $y$ and gives

$$
t_s=\frac{J^2+sG^2 y}{1+s}
    \ge \frac{e^2+sg_*^2 y}{1+s}\ge T,
\qquad |h_s|=JG\ge e g_*.
$$

The ratio decreases with $s$ since $g_*^2y\le e^2$. Because $L\le1$, the arithmetic–geometric mean inequality gives

$$
T\ge\frac{e^2+g_*^2y}{2}\ge eg_*\sqrt{y}\ge eg_*\sqrt{\eta}.
$$

The row-3 pinch preserves the minus coordinates and produces squared radius $s_3\le q$. Its square yields

$$
t_0=\frac{t_s^2+s_3 h_s^2\eta}{1+s_3}
\ge\frac{T^2+s_3(eg_*)^2\eta}{1+s_3}
\ge\frac{T^2+q(eg_*)^2\eta}{1+q}.
$$

The final ratio decreases with $s_3$ since $T^2\ge(eg_*)^2\eta$. Both monotonicity arguments also hold at the outward upper endpoints used in the checker.

## Exact obstruction to the prior relaxation

At $c=0.819203862$, set $x=0.34829124$, $h_0=-1/50000$, $t_0=e^4/8$, and $r=F(q)/[(1+et_0)^2(a+b)]$, where $a=(1-x)/(1-e)^2$, $b=x/(1+eh_0)^2$, and $\eta=b/(a+b)$. Here $r,x$ are the squared radius and share just after the final prefix row-1 pinch. This point satisfies the prior nonbare-31 constraints and $t_0^2\ge h_0^2 F(q)\eta$. Its positive arm score exceeds the cap by a value in $[2.4581,2.4582]\times10^{-9}$. It violates the new trace constraint. The obstruction script compares the score with rational thresholds by a sign test and squaring.

## Replay of the increment

Closed subdivision covers the prior entry boxes for the returning branches. The checker intersects the minus trace and radius intervals with the necessary bounds and evaluates the empty prefix and bare 31 directly. It uses the inherited PSD bound of 2 for the other tag-10 readout form.

The checker supplements the inherited positive arm bound with a centered interval calculation on nonbare-31 boxes. At the last pinch let $r_f,x_f,J_f,G_f$ be the squared radius, share, and aligned minus coordinates. Put $A=1+J_f^2$, $D=1+G_f^2 x_f$, $C=1+2\sqrt{x_f(1-x_f)}$, and $K=(2799/1000)^2$. For $r_f>0$, squaring the positive arm comparison gives the equivalent condition

$$
K\left(4AD+\frac{(A-Dr_f)^2}{r_f}\right)-16C>0.
$$

The centered test encloses the expression at a point in the box, then adds the interval products of each partial derivative over the full box and each coordinate displacement. The rational chart maps supply the derivatives and integer square root bounds enclose $C$. The arithmetic uses outward integer endpoints at scale $10^{12}$ with 128-bit products. The ordinary and undefined-behavior-sanitized builds gave identical results.

| Entry | Boxes visited | Maximum depth |
| --- | ---: | ---: |
| Empty | 1 | 0 |
| Bare 31 | 1 | 0 |
| Ending 21 | 98,673 | 33 |
| Nonbare ending 31 | 2,555 | 53 |

## Reproduction

Run in this scratch directory with assertions enabled.

~~~sh
prior=/tmp/ch39-8453-evidence/sshx-r542-reachable-122-and-tail-sign.pQpV5o4J/refine-122-native-boundary/certify_nonbare31.cpp
sed -n '/^bool test(/q;p' "$prior" > interval_primitives.inc
TMPDIR="$PWD" g++ -O3 -Wall -Wextra -std=c++17 certify_centered.cpp -o certify_centered
./certify_centered 819203862
TMPDIR="$PWD" g++ -O3 -Wall -Wextra -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined certify_centered.cpp -o certify_centered_ubsan
./certify_centered_ubsan 819203862
python3 -B check_prior_obstruction.py
~~~
