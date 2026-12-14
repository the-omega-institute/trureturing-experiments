# Book #8453 depth-119 portability and proof audit

The depth-119 port certifies $H_w(\tau)<196/25$ for every accepted physical root-0 word of exactly 119 chronological rows in the stated model. The inherited #3805 result certifies $H_w(\tau)\le 196/25$ at depths 113 and 116.

## Proof scope

Use the definite-sheet seed $qq^{\mathsf T}/10$ with $q=(2,1,1,-2)$, all 64 native J.5 addresses, the same retention $c=1-\tau$ in each row, pinching followed by trace-normalized squaring, and the fixed sheet-blind $ZZ+ZX+XZ-XX$ readout. The chart begins at $(R,k,t,h)=(3/4,0,0,0)$.

1. Assume $H_w(\tau)\ge T=196/25$. The eligible squared arm and the bound of 2 on the other absolute scores force $R\in[3/4,4/3]$. The inclusive terminal eligibility and strictly negative early guide cuts from #3800 leave the length-40 canonical cylinder and its exchange. Let $x=\log R_w(\tau)$. The earlier peak cap $T+m$, with $m=1.03361265\cdot10^{-47}$, transfers to $\tau$ at its guide optimizer. Curvature bounds the distance from $x$ to that optimizer by $3\cdot10^{-24}$, placing $\exp(x)$ in the fixed-terminal derivative domain. At that same $x$, $F_w(\alpha,x)\ge\log H_w(\tau)+(2/5)(e(\tau)-e(\alpha))>\log T$, where $e(\eta)=\eta/(2-\eta)$ and $\alpha<\tau$. The inequality is strict even for a tie at $\tau$. The cap, curvature, transfer and trial-slope bounds then give the wide three-pair window.
2. A comparator realized at $\tau$ and the same terminal $R$ has score at most $T$ by the full accepted tail maximum. A strictly negative signed upper therefore excludes a weak hit. The first two exact ledgers give 39 and 169 strict cuts and leave three length-49 cylinders per orientation. For comparator $C$, its strong curvature and the upper $U_C$ give $(3/20)(x-x_{*,C})^2\le \log(T/H_C)\le U_C$. The slope at the reference ratio and the bound on $U_C$ give the outward-rounded closed interval $J$. The tight-gap tree has 107 strict cuts and 58 canonical length-74 leaves plus their exchanges. The internal splits end by length 73. The exact three sign maxima on the $10^{105}$ grid are in [independent-audit.json](independent-audit.json).
3. Each row flips native tag parity. The 45-row prefix is odd, and each canonical suffix sends every odd inlet to tag 10 while its exchange ends at 9. Thus the physical suffix census is $58\cdot3^{45}=171350136979948354521294$ tag-10 joins and zero tag-4 joins. Rooted ratio bounds on the whole closed strength bracket place all 67,338 terminal intervals strictly outside $J$. The below and above counts are 74113019428004807166158 and 97237117551943547355136. The port’s minimum terminal gap numerator is 1992972318287783454093779441474282381 on $2^{128}$. The #3795 ratio-only report independently has 50 closed backward root-ratio boxes and minimum seed separation $486437626250097177331241306197673/10^{35}$, with the same physical joins.

The inference inherits the native invariant box, unique positive matched ratio, matched differentiability and convergence, optimizer and curvature bounds, fixed-terminal strength decay, and same-strength realization of $A,B,C,D$ with the full accepted tail maximum $T$ at $\tau$. The adaptive replay pins the strength bracket by strict signs. The score conclusion is at the crossing. The full bracket is used for ratio interval arithmetic, so the numerical gap is measured in terminal-ratio units.

At 113 and 116 the #3805 proof starts from $H_w(\tau)>T$. It reuses the 58-suffix frontier and the #3795 direct and rebased signed bounds, reducing to 29 suffixes. Recomputing the 58 minima yields 29 strictly negative and 29 positive combined uppers, with largest negative numerator −135800973864183049592 on the $10^{105}$ grid. R533 and R535 reduce to five and then two length-80 suffixes respectively. The exact center constraints are 38 and 39, and the physical tags are 10 and 4. The inherited first-ratio-cut lower bounds are $69/100000$ and $31/4000$. The strict-excess exclusions leave equality permissible in the stated bound. The relocated #3805 replay yields SHA-256 `3c579f944769a555f47a554393740fdf582f67cc24722d35df4c9cb0c5bf047c` and matches the two pinned source reports on all five stage counts, physical tags, center counts, survivors and the independently reported gap floors. [Inherited comparison](inherited-comparison.json)

## Independent computation

The independent checker traverses each signed tree, verifies the strict signs, rounds $J$, checks the #3795 ratio-only boxes, and computes terminal ratios. For side rows the two exact positive factors in the $h$ map increase in their arguments because the derivatives of $(e+v)/(1+ev)$ are $(1-v^2)/(1+ev)^2$ and $(1-e^2)/(1+ev)^2$. The signed ratio multiplier also increases in $e$ and signed $h$ on the checked domain. The script therefore bounds the context gains by rational corner evaluation, rounds each gain to $2^{-128}$, and rounds every chronological ratio multiplication outward. It takes hulls only across prefixes in the same center-count and three-row context class. [Independent checker](audit.py)

This screen reproduces the depth-119 per-suffix below/above word counts and gives minimum gap $2028364664876394624046610927752025273/2^{128}$. The screen of the unpruned 58 suffixes gives 1,552 overlapping interval classes at depth 113 and 286 at depth 116. These class overlaps leave the coarse screen inconclusive at those depths. [Independent data](independent-audit.json)

## Reproduction

The tested interpreter was Python 3.11.2. The package was copied out of the prior evidence tree and the reports copied as regular files. Supplier files were compared byte for byte with the archived Git object `ccafef7567f33b1e9e9fc793b1273d60d45e4f26`, whose first-parent history includes #3800 and #3805. The commands ran with an empty environment except for `PATH`, `LC_ALL` and a scratch `TMPDIR`. The relocated standalone and installed-parent modes both reproduced the expected depth-119 SHA-256 `b26dafc4f631bd0f9886ae4f0ff939a893fcfab26f66ec317aef894b724ba5d3`. The checker rejected optimized Python and a byte change to an input report.

From this audit directory, use the copied suppliers and existing reports:

```bash
set -e
cd 'relocated case/report work'
landed=../supplier/ch39-folded-pell-signed-endpoint
package=../package
run_python() {
    env -i PATH=/usr/bin:/bin LC_ALL=C TMPDIR=../tmp python3 -EBS "$@"
}
run_python "$package/replay.py" --source "$landed" \
    ../pinned/three-pair.json ../pinned/tight-gap.json ../pinned/adaptive.json > depth-119.pinned.json
cmp depth-119.pinned.json ../pinned/port-119.json
run_python "$landed/three_pair_gap.py" > three-pair.json
run_python "$landed/tight_gap.py" > tight-gap.json
run_python "$landed/../ch39-folded-pell-global-tail/replay.py" --adaptive > adaptive.json
for report in three-pair tight-gap adaptive; do cmp "$report.json" "../pinned/$report.json"; done
run_python "$package/replay.py" --source "$landed" \
    three-pair.json tight-gap.json adaptive.json > depth-119.json
cmp depth-119.json ../pinned/port-119.json
run_python "$landed/depth-113-116/replay.py" \
    ../pinned/tight-gap.json ../pinned/finite.json > depth-113-116.json
cd ../..
python3 -EBS audit.py > independent-audit.json
python3 -EBS compare-inherited.py > inherited-comparison.json
```

The `finite.json` input is the exact landed #3795 report, SHA-256 `c5ae40b10c05ba2fe653cc29234240148939feee8c7eca0f6c9b8e591d847d09`. The original R544 checker also reproduced its original output with SHA-256 `ba326c0a25f4588447dc9a75aad77b863930aaf1e78c48bee57a7ba91d802b0b`. All 13 fields shared by the R544 and R545 JSON outputs agree. The R544 command retains fixed archive paths. The port takes its sources and report files as arguments and pins all three report contents.
