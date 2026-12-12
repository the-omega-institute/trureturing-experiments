# Folded cap 1293 multiple-cylinder certificate

Use the registered record-deterministic nine-symbol model at paid cap 1293 with the fixed supported public label, signed frame, assignment $+1$, and precommitted larger-allowance schedule. Erasures cost one attempt and early decisions freeze under padding. Release both conditional floors at $(5,1)$, $u=(7,2)$, and $v=(8,3)$. At the other 33 two-record prefixes with first symbol 5 through 8, require each worst good-port conditional risk to be at least its R137 directed lower endpoint minus $1/6000000$. The first-record continuations for 0 through 4 and the continuation at $(5,1)$ are arbitrary. On the common padded 1291-record suffix, let $D$ consist of records accepted at $u$ and rejected at $v$. Reverse disagreement is unrestricted. [Registered model and ordered symbols](https://github.com/the-omega-institute/trureturing-experiments/blob/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/folded-singlet-herald-transport.md#L1695-L1785) · [Landed #3435 proof and folds](https://github.com/the-omega-institute/trureturing-experiments/blob/13d805964918b1f6573da3dc940d7c330d7c6699/experiments/quantum-geometry/replay/folded-singlet-cap1293-single-cylinder.md)

Let $E$ be a fixed union of distinct six-record cylinders with at most $k_j$ words starting with symbol $j$, where $k$ is a vector of nine nonnegative integers. Write $N$ and $S$ for the attained null and signal row banks, normalized to probability vectors. If $D\subseteq E$, $k_0\le k_1$, and $\max_{s\in S}s\cdot k\le 7/10$, then **charged size at most $1/100$ implies charged miss at least**
$$
\frac{7741042957652640580173730708097609519894748019}
     {774101758948535523387609000000000000000000000000}
\approx 0.0100000327711014632029084764337761595085197469 .
$$
Every entry of attained row $S_1$ is at least $1/25$, so the score condition implies $\sum_j k_j\le17$. The seventeen-word example below attains this bound. The result adds to the main three-release certificate of #3435. Its fourth-release and shared-decision variants have separate premises. Unrestricted deterministic feasibility at cap 1293 remains open in the inherited $[1293,1294]$ bracket.

## Profile bounds

For $0\le k_j\le32$ and $k_0\le k_1$, the separate exact suprema over containers obeying the caps and the respective legal causal laws are
$$
\sup_E P_N^*(E)=(8/25)^5\max_{n\in N}n\cdot k,\qquad
\sup_E P_S^*(E)=(9/50)^5\max_{s\in S}s\cdot k .
$$
Here $P_H^*(E)$ is the supremal probability under the legal hypothesis-$H$ suffix laws. After the first retained symbol, disjointness and five conditional column bounds yield at most $k_j(8/25)^5$ under null and $k_j(9/50)^5$ under signal. These bounds hold at every supported full raw past. The null first-row score is bounded by the maximum over $N$. Each of the three extra enclosing signal rows moves the corresponding attained row's symbol-1 mass to symbol 0, changing the score by $s_1(k_0-k_1)\le0$, where $s_1$ is the row's mass on symbol 1. The upper bounds use the cap vector even if the actual counts in $E$ have more words starting with 0 than with 1.

For null equality, choose $k_j$ distinct tails from $\{3,4\}^5$ after each $j$ and paste row $N_0$ after a maximizing attained first row. Row $N_0$ puts mass $8/25$ on each of 3 and 4. For signal equality, use tails from $\{7,8\}^5$ and paste an attained signal row with mass $9/50$ on each of 7 and 8. Both constructions have 32 available tails after each $j$. The maximizing containers can differ by hypothesis.

## Charged fold

The anchors have the same hypothesis-wise suffix-law families by rectangularity. For the same policy, the null acceptance-indicator difference between $u$ and $v$, and the signal rejection-indicator difference between $v$ and $u$, are each bounded above by $1_D$. Taking the difference of suprema on the common law family yields $A_u-A_v\le P_N^*(E)$ and $B_v-B_u\le P_S^*(E)$.

The two #3435 attained-row folds bound the same root risk pair. At charged size at most $1/100$ they give the charged miss floor
$$
\frac{1}{100}+(1-a)\bigl(\delta-\min(cP_N^*(E),fP_S^*(E))\bigr),
$$
with the landed excess $\delta$, charge $a=809539/13750809539$, $f=9/500$, and $c=(510283/500000)f$. For all admitted profiles the signal term is at most $f(9/50)^5(7/10)=3720087/1562500000000$. The ratio $\delta/[f(9/50)^5]$ lies strictly between $7/10$ and $71/100$, and the attained scores for integer profiles are multiples of $1/100$.

## Strict coverage and boundary checks

Each row gives the worst masses for one fixed union. Compute them by maximizing the row dot at every occupied prefix of its word tree. The attained and enclosing signal maxima agree for these examples.

| Container $E$ | Attained signal score | $P_N^*(E)$ | $P_S^*(E)$ |
| --- | ---: | ---: | ---: |
| $[j77777]$ for $0\le j\le6$, plus $[377778]$ | $7/10$ | $177147/976562500$ | $413343/3125000000$ |
| $[17x]$ for $x\in\{7,8\}^4$, plus $[377777]$ | $7/10$ | $1003833/1953125000$ | $413343/3125000000$ |
| $[j77777]$ for $j\in\{1,3,4,5,6,7\}$, plus $[377778]$ | $71/100$ | $3365793/15625000000$ | $4192479/31250000000$ |

For each union, use the R137 continuations outside $u,v$, accept exactly $E$ at $u$, and reject at $v$. This one deterministic controller meets both floors at all 33 controlled prefixes. Taking two successive maxima over the null rows with the R137 leaf uppers and the two replacement leaves yields a charged-size upper bound of $275016130665152417085260891/27501619078000000000000000000<1/100$ in all three cases. Each of the first two unions contains supported words with distinct first symbols, so its realized disagreement cannot fit in any one five- or six-record cylinder. These witnesses certify strict additional coverage among size-admissible policies. They attain the displayed fold-loss ceiling in the calculation using supremal union masses. For the eight-word union, summing single-word column-product bounds gives $1240029/3906250000$ and $2539107/15625000000$. Both weighted bounds from those sums exceed $\delta$.

The third union has $\min(cP_N^*(E),fP_S^*(E))>\delta$, so increasing the cutoff to $71/100$ fails to give a uniform exclusion by this union-mass calculation. Feasibility under that enlarged premise remains open by this argument. The size condition also matters for the witness construction. Use the first 11 lexicographic words $3x$ with $x\in\{3,4\}^5$. The profile has score $33/50$, while the charged-size lower bound for the same R137 construction is $276406605033504120027972723/27501619078000000000000000000>1/100$.

## Regeneration

From the directory containing the companion Python checker, run the Bash block with Python 3.11, a C++17 compiler, curl, tar, and sha256sum. The native regeneration takes several minutes. It produces the R137 dispatch and R217 support captures from pinned public sources, then uses the landed #3435 checker to reconstruct the shared fold. That checker verifies all 32,001 horizon-1291 cells against the packed R3297 grid and authenticates the horizon-1292 row from the R217 checker. The companion checker verifies the baseline JSON and other input digests, then replays the profile constants, the concrete word-tree maxima, and the directed size bounds. [Pinned regeneration inputs](https://github.com/the-omega-institute/trureturing-experiments/tree/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/replay) · [Landed #3435 checker](https://github.com/the-omega-institute/trureturing-experiments/blob/13d805964918b1f6573da3dc940d7c330d7c6699/experiments/quantum-geometry/replay/folded-singlet-cap1293-single-cylinder.py)

```bash
(
set -euo pipefail
checker="$PWD/folded-singlet-cap1293-multiple-cylinders.py"
result="$PWD/folded-multiple-cylinders.json"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
cd "$work"

repo=https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments
root=experiments/quantum-geometry
inputs=c5342997335397e690865a3ae142f3cf61ca51cb
baseline=13d805964918b1f6573da3dc940d7c330d7c6699
archive=replay/folded-nine-symbol-inputs
grid=replay/folded-singlet-cap1293-seven-feasible-grid
for path in \
    folded-singlet-herald-transport.md \
    replay/folded-singlet-charged-nine-symbol-tolerance.{cpp,py} \
    "$archive"/{inputs.tar.gz,archive-sha256.txt,input-sha256.txt} \
    "$grid"/{support-output.cpp,support.in,certificate.in} \
    replay/folded-singlet-cap1293-seven-feasible.bin.gz
do
    curl -qfsSL --retry 3 "$repo/$inputs/$root/$path" -o "${path##*/}"
done
curl -qfsSL --retry 3 "$repo/$baseline/$root/replay/folded-singlet-cap1293-single-cylinder.py" \
    -o folded-singlet-cap1293-single-cylinder.py
printf '%s\n' '8e07305e4537ddc51d80e26a19e46cadb9649eb7916008d90cb3468c1b973b44  folded-singlet-cap1293-single-cylinder.py' |
    sha256sum -c -
sha256sum -c archive-sha256.txt
tar -xzf inputs.tar.gz
sha256sum -c input-sha256.txt

c++ -std=c++17 -O3 folded-singlet-charged-nine-symbol-tolerance.cpp -o prefix
c++ -std=c++17 -O3 support-output.cpp -o repair-support
./prefix 9 3 1293 10 16 frontier3.tsv root-input.tsv dispatch-risk.tsv > prefix.out
./repair-support 1290 0 2 support.in < certificate.in > repair-support.tsv
python3 -IB folded-singlet-cap1293-single-cylinder.py \
    folded-singlet-herald-transport.md folded-singlet-charged-nine-symbol-tolerance.py \
    dispatch-risk.tsv repair-support.tsv folded-singlet-cap1293-seven-feasible.bin.gz \
    > single-cylinder.json

python3 -IB "$checker" single-cylinder.json \
    folded-singlet-charged-nine-symbol-tolerance.py dispatch-risk.tsv \
    > folded-multiple-cylinders.json
printf '%s\n' '0d89f971a11da7f64b88b22a088ec0105c9c65744e5b696960c5a98a4829aea4  folded-multiple-cylinders.json' |
    sha256sum -c -
mv -- folded-multiple-cylinders.json "$result"
)
```
