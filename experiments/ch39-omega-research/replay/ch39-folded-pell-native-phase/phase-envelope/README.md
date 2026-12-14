# Exact replay of the Pell fractional-phase witnesses

The seven rational retentions below use the native model at trureturing commit
`33b070763fe518b562f133e8d4abe9b2ea54f734`. A word is a chronological list of
native beat addresses. It uses one $c=1-\eta$ throughout. The seed is
$Z_0=ww^{\mathsf T}/10$ with $w=(2,1,1,-2)^{\mathsf T}$. For each native
gate $G_g$, form $Y=G_g Z G_g^{\mathsf T}$,
$M=cY+\eta\operatorname{diag}(Y)$, and $Z'=M^2/\operatorname{tr}(M^2)$.
The score is the signed terminal trace $s=\operatorname{tr}(ZB)$ for the
fixed laboratory Bell reader $B$ with $L=2\sqrt 2$.

## Fractional-phase construction

Write $a=(1+c)/(2c)$, $d=\log(a^2c)$,
$H=\log(4/3)/\log a$, and $T_*=2\log(4/3)$. Let
$q=\lfloor H\rfloor$, $p=q\bmod 2$, $k=(q-p)/2$, and
$j=\operatorname{nearest}((H-q)\log a/(2d))$. Each sample gives strict
floor and rounding comparisons. The actual word is $A^kF^j(2)^p$, where
$A=(0,10)$ and $F=(11,16,11,16,0,10)$. The checker recovers
$n=q+6j$ and $m=2j$ for the number of beats and central pullback rows.
The two blocks return the gate product to $I$. Their row lists are
`[0,0]` and `[2,0,2,0,0,0]`. Address 2 uses side row 1 and satisfies
$G_2^{\mathsf T}BG_2=B$, so it preserves the positive Bell eigenspace.

The staged proof proposes an optimal scaled length $T_*+6\theta$ as
$\eta\downarrow0$ with $\{H\}\to\theta\in(0,1)$, among families
with $L-|s|=(7L/32)\eta^2+o(\eta^2)$. Its all-word lower bound uses
the uniform three-row log recurrence on bounded $n\eta$ and the
spectral implication $\log R=o(\eta)$ for coefficient-optimal words.
Conditional on those two inputs, the integer
$z=n-3m-\lfloor H\rfloor$ must be at most zero eventually. This follows
from $z-\{H\}+md/\log a=o(\!1)$, $md/\log a\ge0$, and
$\theta<1$. Then $d/\log a=\eta/2+O(\eta^2)$ gives
$\liminf\eta m\ge 2\theta$ and the length bound. The finite replay checks
the proposed attaining words. The all-word lower bound and the
nearest-integer endpoint laws retain their written-proof scope.

## Certified finite results

Define the normalized cubic residual by
$$
C=\frac{1-s/L-(7/32)\eta^2}{\eta^3}.
$$

Every row certifies $s>14/5$, $n\eta<7$, $\lvert\log R\rvert<4\eta^2$,
and $\lvert C\rvert<1/2$. The choice of $1/2$ is a finite acceptance
bound for these cases. At each odd $q$, dropping the final beat
gives $C>1/2$. Shortened-word comparison here uses precisely the same
prefix. The full receipt encloses the actual signed score, $C$, the
unscaled residual $LC$, the phase, and
$T_*+6\{H\}-\eta n$.

| $\eta$ | $q$ | $j$ | $n$ | Address 2 | $\{H\}$, displayed approximately | $C$, outward enclosure |
|---|---:|---:|---:|---|---:|---|
| $1/32$ | 17 | 31 | 203 | yes | 0.979746 | [0.319116, 0.319117] |
| $1/64$ | 36 | 25 | 186 | | 0.391593 | [0.440353, 0.440354] |
| $1/128$ | 73 | 27 | 235 | yes | 0.214993 | [0.308109, 0.308110] |
| $1/192$ | 110 | 7 | 152 | | 0.038330 | [0.433179, 0.433180] |
| $1/257$ | 147 | 112 | 819 | yes | 0.437015 | [0.306376, 0.306377] |
| $1/510$ | 293 | 2 | 305 | yes | 0.004167 | [0.305534, 0.305535] |
| $1/512$ | 294 | 79 | 768 | | 0.154896 | [0.430989, 0.430990] |

The checker certifies the floor and nearest integer with both rational
powers and a rational logarithm series with an explicit tail bound.
It propagates each word independently in the laboratory basis and in
the moving frame, with outward-rounded integer dyadic arithmetic.
It checks all sixteen terminal entries after changing coordinates.
It also checks ten short word prefixes against a homogeneous exact
integer fold and verifies 192 native frame transport cases. The Bell
block and kernel check yields the weighted-compression coefficient
$2((1-z^2)/4)^2+(1+z^2)/8=7/32$ for $z^2=1/2$.

## Replay and provenance

Keep `replay.py`, `model.json`, and `replay.json` together. Python 3.12
or newer and its standard library suffice. Run from any working directory.

~~~sh
set -o pipefail
python3 -I -B /path/to/replay.py | cmp /path/to/replay.json -
~~~

The portable model digest is checked on every run. With
`--trureturing /path/to/trureturing`, the checker verifies the three
Lean blob hashes at the exact Git commit and extracts the seed, frames,
64 literal gate matrices, and reader again. Git objects already present in the local checkout suffice. The exact finite enclosures are in [replay.json](replay.json). Its `cubic_residual` field uses the score units. The `cubic_residual_without_parity_beat` field uses normalized loss units. The [written derivation](phase-proof.md) states the open-ended word comparison and the role of the limiting fractional phase.

The written argument also uses the finite reader and frame classification over
all cumulative gate products. To reproduce it against the pinned source, run

~~~sh
set -o pipefail
python3 -IBS verify_phase_frames.py /path/to/trureturing | cmp exact-frames.json -
~~~

## Fifth-order radial comparison

On the Bell-localized input, use the pullback coordinates
$(p,q,u,v,t)$, with $p+q=1$, $r=\sqrt{u^2+v^2}=1-q-2b$ and
$z=v/u$. Here $b$ is the smaller eigenvalue of the first block.
Let $\eta=1-c$ and $a=1-\eta/2$. A side row of sign $\epsilon$
sends the inlet to
$(cp+\eta/2,cq+\eta/2,cu,av+\epsilon\eta t/2,at+\epsilon\eta v/2)$.
The central row multiplies $v$ and $t$ by $c$.
The trace-normalized square gives the radial loss $1-r=2b+q$.

The exact check first evaluates the fourth-last row at $z=1$ and
zero smaller eigenvalues. It uses the successive inlet ratios
$c/a^2$, $1/a$ and $c/a$ for the third-last side, center and final
side. The final radial coefficients through order four are
$7/32$, $19/64$ and $621/2048$ in orders two, three and four. In
order five, opposite side signs with a side fourth-last row give
$2269/8192$. Identical signs increase that coefficient by $192/8192$.
A central fourth-last row increases either value by $24/8192$.
[Exact coefficients](quintic-exact.json)

The checker works in the truncated rational series modulo
$\eta^6$. Scaling $u,v,t$ by $\sqrt{2}$ makes the coefficients rational.
It binds the phase model and computes all six entries in the recorded
table. The calculation concerns the radial part of the written
asymptotic comparison. The all-depth infimum also uses a uniform
localization estimate and finite witness words with small angular loss.

~~~sh
set -o pipefail
python3 -IBS /path/to/quintic.py | cmp /path/to/quintic-exact.json -
~~~
