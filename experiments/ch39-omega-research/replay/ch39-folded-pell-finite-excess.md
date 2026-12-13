# Two finite strict-excess witnesses for the native Pell protocol

These certificates use the definite-sheet seed, the 64 native addresses,
the fixed Bell readout, and one common retention $c=1-\eta$ per word.
Both words end at accepting state 10 of the native terminal automaton.
The score intervals below are outward enclosures of $L^2-196/25$.

| Strength $\eta$ | Chronological retained rows | Depth | Squared excess in units of $10^{-15}$ |
| --- | --- | ---: | ---: |
| $0.187101096662$ | $3^{1194}\,1^{2245}\,2312132132$ | 3,449 | $[194,195]$ |
| $0.1871010966621$ | $3^{819222}\,1^{1539371}\,2312132132$ | 2,358,603 | $[103,108]$ |

The second score is strictly above $14/5$ at the exact rational
strength in the table. That finite word keeps its accepting tag and
has continuous score as the single common strength changes, so its
strict excess extends to a right neighborhood. This gives
$\eta_{\sup}>0.1871010966621$, improving the previously certified
lower strength $0.18710108$ by $1.66621\times 10^{-8}$.
The exact supremum and finite active attainment at it remain open.

## Native recurrence and acceptance

The replay includes the 16-state DFA from the native language
derivation. It starts at 0 and accepts at $\{0,2,4,10\}$, where a
native addressed realization attains the Bell arm sum in magnitude.
For the compressed word, four row-3 symbols reach state 14 and each
additional pair of row-3 symbols keeps it there. One row 1 then reaches
9, which is preserved by pairs of row 1. The ten-symbol tail takes
state 9 to 10.

Write $(u,v,t,d)=(2x,a+b,1-z,a-b)/(1+z)$ for the co-moving
Pauli payload $(x,a,b,z)$. Set $R=v/u$, $s=\sqrt{1-u^2-v^2}$
and $h=d/v$. The seed in $(R,s,t,h)$ is $(3/4,0,0,0)$.
The pinch scales the two plus coordinates by $A,D$ and gives
normalized minus coordinates $J,\sigma GvD$. With
$e=(1-c)/(1+c)$ and $g_e(y)=(e+y)/(1+ey)$, the four factors are
~~~math
(A,D,J,G)=
\left(\frac{1-e}{1+et},\frac{1+\sigma eh}{1+et},g_e(t),g_e(\sigma h)\right)
~~~
on a side row ($\sigma=1$ on row 1 and $\sigma=-1$ on row 2).
On row 3 use $(A,D,J,G)=(1,c,t,h)$ and $\sigma=1$.
Let $P=R^2/(1+R^2)$, $Y=(1-s^2)PD^2$ and
$Z=(1-s^2)((1-P)A^2+PD^2)$. Normalized squaring gives
~~~math
(R',s',t',h')=\left(RD/A,\frac{1-Z}{1+Z},
\frac{J^2+G^2Y}{1+Z},\sigma JG\right),\qquad
L^2=\frac{4(1-s^2)(1+R)^2}{(1+R^2)(1+t)^2}.
~~~
Here $Z$ is the squared radius of the pinched plus block, which is
at most 1 by positivity. The score formula follows from
$L=2(u+v)/(1+t)$, which is nonnegative along the physical words.
The landed native model and coordinate map are recorded in
$\texttt{ch39-folded-pell-native-language.md}$ and
$\texttt{ch39-folded-pell-periodic-attainment.md}$.

## Direct verification of all 3,449 rows

Run every symbol from the seed and check the DFA from its start state.
Each step encloses the exact rational recurrence by rounding the
lower and upper endpoints outwards on a $10^{-165}$ grid. The
resolution accommodates the ratio of order $10^{-108}$ after the
initial row-3 block. The resulting strict excess follows from the
final interval for the squared score alone.

## Analytic compression for the stronger lower estimate

For the second word the replay encloses the state after
$J_0=1539371-250$ side rows. It then directly iterates the last
250 row-1 symbols and the ten-symbol tail. This calculation uses
Fraction endpoints and outward $10^{-48}$ rounding. Logarithms are
enclosed after exact power-of-two reduction with a 32-term atanh
series and a geometric bound for its positive remainder.

**Uniform bounds used in the compression.** On the audited retention
interval $[16257/20000,203233/250000]$, the physical orbit stays in
$0\le s\le 1/4$, $0\le t\le M$, $|h|\le M$, where $M=137/10000$.
Indeed the factors $A,D$ are at least $4/5$, so
$Z\ge (15/16)(4/5)^2=3/5$ whenever the input lies in the rectangle.
On side rows $|J|,|G|\le g_{e_{\max}}(M)$ and $Y\le Z$. This
bounds both $t'$ and $|h'|$ by $g_{e_{\max}}(M)^2<M$. On row 3
$t'\le 2M^2<M$ and $|h'|\le M^2$. The extension of row 1 to
$R=0$ also maps the transverse rectangle into itself because
$Z=(1-s^2)A^2\le 1$ there.

Write $w=(s,t,h)$, let $F_R$ be the transverse row-1 map at
input slope $R$, and put $A_1(h)=(1+eh)/(1-e)$ for the
row-1 ratio multiplier. The rational audit checks the constants in
~~~math
\begin{aligned}
\|F_0(w)-F_0(\bar w)\|_\infty &\le \alpha\|w-\bar w\|_\infty,
&\quad \alpha&=16/25,\\
\|F_R(w)-F_0(w)\|_\infty &\le 2R^2,\\
|\log A_1(h)-\log A_1(\bar h)| &\le \gamma |h-\bar h|,
&\quad \gamma&=11/100,\\
A_1(h)&\ge 11/10.
\end{aligned}
~~~
For the first bound, at $R=0$ the absolute gradient sum of $Z$ is
at most $1/2+2e_{\max}$ since $A\le 1$ and $|A_t|\le e_{\max}$.
Use $A\ge 89/100$, $|J|,|G|\le 3/25$, and
$|J_t|,|G_h|\le 101/100$ to majorize the three transverse
Jacobian row sums. For the second bound, $|Z(R)-Z(0)|$ and $Y$
are each at most $(101/100)^2 R^2$ at the same $w$.
Using $1+Z\ge 8/5$ in both states bounds the differences in
$s'$ and $t'$, and $h'$ is independent of $R$.

**Inlet and cutoff.** After $n=819222$ row-3 steps,
$R=(3/4)c^n$ and $t=h=0$. For row 3,
$1-Z\le s^2+R^2$, so the rectangle gives $s'\le s/4+R^2$.
Throughout the last 1,000 row-3 inputs,
$R\le (3/4)(5/6)^{1000}$. Summing the geometric series gives
an inlet bound $b=(1/4)^{1001}+((3/4)(5/6)^{1000})^2/(3/4)<10^{-50}$
for $s$.

Let $w_*$ be the fixed point of $F_0$ and $\lambda=\log A_1(h_*)$.
The outward replay of 140 iterates from the zero transverse start,
enlarged in each coordinate by $\alpha^{140}/4$, encloses $w_*$.
Comparing the physical orbit with $w_*$ gives
$D_{j+1}\le\alpha D_j+2R_j^2$ for $D_j=\|w_j-w_*\|_\infty$.
Before and through a first hit of a ceiling $\delta\le 1$, the
log-ratio discrepancy from $\log((3/4)c^n)+j\lambda$ is less than
4. For each step in that comparison its input slope is below
$\delta$. The growth lower bound gives an input square sum of at most
$1/(1-(10/11)^2)$, so summing the recurrence bounds the discrepancy
by $\gamma(1/4+2/(1-(10/11)^2))/(1-\alpha)<4$.
At $\delta=10^{-10}$, the replay checks that the increasing
prediction at $J_0$, even with 4 added, lies strictly below
$\log\delta$. This also bounds the inlet below the ceiling and
rules out a first hit through $J_0$.

**State at the cut.** Comparing the physical orbit with the $R=0$
orbit from zero gives an accumulated log-increment error of at most
$\gamma(b+2\delta^2/(1-(10/11)^2))/(1-\alpha)$.
The replay sums the first 140 zero-orbit increments and uses
$\lambda$ for the rest, with an additional error at most
$\gamma\alpha^{140}/(4(1-\alpha))$ by contraction. Outward log
comparisons turn the resulting log-ratio interval into a slope
bracket. At the cut, $D_{J_0}\le\alpha^{140}/4+
2\delta^2/(1-\alpha)$ by iterating the recurrence for $D_j$.
Enlarging the fixed-point enclosure by this amount gives the
transverse input for the final 260-row replay.

## Replay

From the experiment tree root, run the standard-library replay and
compare its output with the saved certificate.

~~~sh
python3 -IBS experiments/ch39-omega-research/replay/ch39-folded-pell-finite-excess.py |
  diff -u experiments/ch39-omega-research/replay/ch39-folded-pell-finite-excess.json -
~~~

The finite computations come from the R506 sharper-suffix certificate.
The compression uses the R505 row bounds on the R504 native retention
rectangle. The recurrence, DFA, precision choices, and rational
inequalities needed by the two finite replays are included in the
script. [Replay](ch39-folded-pell-finite-excess.py) ·
[Certificate](ch39-folded-pell-finite-excess.json)
