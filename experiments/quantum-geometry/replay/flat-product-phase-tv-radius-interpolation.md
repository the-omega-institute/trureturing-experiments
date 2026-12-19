# TV-radius interpolation for the stopped 279-shot policy

The policy is the stopped adapter of the frozen all-layer selector with action-table SHA-256 `3cff658f6091c69718d42e5a8df407e1cf886447d28461b9e3cc0b8243bcc270`. It accepts the physical action index after pair swap, uses the same caps and independent terminal bits, and stops only when the terminal vote is constant on the reachable one- or two-shot suffix. Extending a stopped adversary with nominal rows and restricting a full-horizon adversary to the paid prefix preserves the output law. Thus the stopped and full-horizon worst risks agree at every radius in this argument.

One persistent fixture $(x,y,c,z)\in\{\pm1\}^4$ has class $xycz$, with fresh unfiltered copies, 25 product midpoint settings and 25 raw fine reports. At every paid shot the fine-report row conditional on the true fixture, actual setting and entire accessible past has half-$\ell^1$ TV at most $t$ from the corresponding Born row. Private memory is allowed under this conditional constraint. The R167 data have raw mass floor $3/125$. A projected row with $k$ live axes has stay mass $1-20k/125$ and masses $14/125,6/125$ for the oriented plus and minus of each axis. Its nonempty mass floor is $m=6/125$.

Put $H=279$, $u=24626849/500000000000$, $v=985073961/20000000000000$, and $c=1/20$. The accepted ordered two-shot replay bounds the worst risks at $u,v$ by
$$
U=499999999999822256647/10^{22},\qquad V=500000000004135152739/10^{22}.
$$
It uses anchor $54139953/2^{40}$, anchor risk upper $109950908149/2^{41}$, nominal fixed-policy lower $4958642471569/10^{14}$, and dual numerators $1000277597890299260776903,277584909574893228200$ over $10^{24}$. The source digests and exact fractions for the two endpoints are in the endpoint replay output.

## Radius interpolation

For each fixture, average at fixed time and score, preserving the score marginals by induction and using convexity of the conditional TV ball. On the projected row, every direction with TV at most one is a convex combination of zero and elementary transfers. A transfer table fixes an ordered recipient and donor, or zero, at every time-score entry. Independently mixing the entries gives any such projected law since each entry is encountered at most once per trajectory. A raw lift of each fixed-table row is legal for every radius in $[u,v]$ because the single donor mass is at least $3/125>v$. Hence each table is admissible at both interpolation endpoints and the worst risk is the maximum of the fixture-table polynomials.

For a fixed table, use independent ternary letters with mass vector $P_t=(m+t,1-2m,m-t)$. For an active transfer from $j$ to $i$, decode plus into $i$, minus into $j$, and neutral with row $(p-me_i-me_j)/(1-2m)$. For a zero transfer all letters decode with row $p$. The decoder is stochastic and independent of $t$, inducing projected row $p+t(e_i-e_j)$ for an active transfer. The full terminal error polynomial is $F(t)=E_t[b]$, where $b\in[0,1]$ is the fixed conditional terminal error for each word.

At radius $t$, the independent scores $Z_i=\partial_t\log P_t(W_i)$ have mean zero and second moment $J(t)=2m/(m^2-t^2)$. Differentiating the finite product twice gives $F''=2E_t[(b-F)\sum_{i<j}Z_iZ_j]$. The pair products are orthogonal, since distinct pairs leave at least one factor whose expectation is zero. TV nesting gives $0\le F(t)\le V<1/2$ on the interval. Therefore
$$
 |F''(t)|^2\le 4V(1-V)\binom{279}{2}\left(\frac{2m}{m^2-v^2}\right)^2 <3600^2.
$$
Apply ordinary convexity to $F(t)+1800t^2$ and bound both endpoint values. For every fixture and transfer table,
$$
 F(t)\le Q(t)=U+\frac{V-U}{v-u}(t-u)+1800(t-u)(v-t).
$$
Taking the maximum gives $R(t)\le Q(t)$. The derivative is bounded below by $(V-U)/(v-u)-1800(v-u)>0$. The unique root of $Q-c$ lies strictly between 49.2536980020606032 and 49.2536980020606033 ppm using either the exact or the outward-rounded endpoint fractions. The rounded chord has more than $10^{-23}$ risk margin at the lower of those two radii. At 49.2536980020606 ppm it has
$$
 c-Q(t)=3490683973616281/125000000000000000000000000000000000>0 .
$$
By TV nesting and the inherited nominal full-history 278-shot lower bound $2276575517214829069/45515100937101770752>c$, minimum paid hard cap 279 extends through 49.2536980020606032 ppm. The actual policy crossing needs a separate risk lower bound.

## Replay

Generate the accepted stopped-policy endpoint report and pass it to the
scalar checker. The checker pins its exact bytes and evaluates the
corrected chord with rational arithmetic.

```sh
replay=experiments/quantum-geometry/replay
report=$(mktemp)
python3 -IBS "$replay/flat-product-phase-r163-stopped-cap.py" certificate > "$report"
python3 -IBS "$replay/flat-product-phase-tv-radius-interpolation.py" "$report"
```

[Stopped-policy certificate](flat-product-phase-r163-stopped-cap.md)
