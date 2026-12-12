# Folded cap 1293 single-cylinder certificate

For the registered record-deterministic nine-symbol model at paid cap 1293, fix the supported public label, signed frame, assignment $+1$, and precommitted larger-allowance schedule. Count erasures as attempts and freeze early decisions under padding. Release both R137 floors at $(5,1)$, $u=(7,2)$, and $v=(8,3)$. At the other 33 late two-record prefixes with first symbol 5 through 8, require each worst good-port conditional risk to be at least its R137 directed lower endpoint minus $1/6000000$. The first-record continuations for 0 through 4 and the legal continuation at $(5,1)$ are arbitrary. Define $D$ on the common padded 1291-symbol suffix horizon as the records accepted at $u$ and rejected at $v$. Reverse disagreement is unrestricted. [Registered model and ordered symbols](https://github.com/the-omega-institute/trureturing-experiments/blob/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/folded-singlet-herald-transport.md#L1695-L1785)

At charged size at most $1/100$, the charged miss is at least $0.0100000248400484084217\ldots$ if $D$ lies in a single cylinder chosen from the 58,057 certified five-record cylinders and the 8,928 six-record children of the 992 inconclusive five-record cylinders. These 66,985 cylinders form a prefix-free list of containers. Every individual six-record cylinder gives the stronger floor $0.0100018013026261728769\ldots$. The enlargement is strict among size-admissible policies. Use R137 outside $u,v$, accept at $u$ exactly on $[227770]$, and reject at $v$. The resulting $D=[227770]$ has inconclusive five-record parent $22777$. The charged size upper bound is $275016130665152417085260891/27501619078000000000000000000<1/100$.

Let $A_0,B_0$ be the worst good-port root risks and $A_u,A_v,B_u,B_v$ the corresponding suffix risks. Set $w=510283/500000$, $f=9/500$, $c=wf$, $a=809539/13750809539$, and $t=(1/100-a)/(1-a)$. The attained-row folds give the two lower bounds $wA_0+B_0\ge (1+w)t+\delta-c(A_u-A_v)$ and $wA_0+B_0\ge (1+w)t+\delta-f(B_v-B_u)$ with the common excess

$$
\delta=\frac{169844021295798240830391645237229081340729}{70368744177663750000000000000000000000000000000}.
$$

The common hypothesis-wise suffix-law families bound $A_u-A_v$ by the worst null probability of $D$ and $B_v-B_u$ by the worst signal probability of $D$. For a cylinder $[z]$, multiplying column maxima of the null bank or enclosing signal bank gives respective probability bounds $M_N(z)$ and $M_S(z)$. The charged miss floor at charged size at most $1/100$ is $1/100+(1-a)(\delta-\min(c M_N(z),f M_S(z)))$. The strict witness uses a two-level maximum over null rows with the directed R137 leaf uppers and the two replacement leaves.

The replay also reports the 25 individual fourth releases certified for every single six-record cylinder, and the five-record variant that releases $(7,0)$ and requires equality of the padded decisions at $(5,1)$ and $(7,0)$. Each has its own mask. Unrestricted deterministic cap-1293 feasibility remains open in the inherited paid-cap bracket $[1293,1294]$. The seven-record result accompanying the packed grid concerns a continuous outer relaxation. [Seven-record result](https://github.com/the-omega-institute/trureturing-experiments/blob/344f94a33c7eef44224e174c30585993ce575b07/experiments/quantum-geometry/replay/folded-singlet-cap1293-seven-feasible.md)

## Reproduce from public inputs

Run from the directory containing `folded-singlet-cap1293-single-cylinder.py`. The commands use Bash, Python 3.10 or later, a C++17 compiler supporting 128-bit integer arithmetic, `curl`, `tar`, and `sha256sum`. The replay was verified on Linux with GCC 12.2.0 and Python 3.11.2.

All ten source files are available at merge `c5342997335397e690865a3ae142f3cf61ca51cb`. The prefix generator and three archive files there are byte-identical to the #3119 merge `0dd32f0df1d9cace48a1181386d6db9739b1de6b`. The packed grid is byte-identical to the #3297 merge `344f94a33c7eef44224e174c30585993ce575b07`. [R137 archive and recipe](https://github.com/the-omega-institute/trureturing-experiments/blob/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/folded-singlet-herald-transport.md#L1937-L1966) · [R137 dispatch recipe](https://github.com/the-omega-institute/trureturing-experiments/blob/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/folded-singlet-herald-transport.md#L2060-L2084) · [R217 support recipe](https://github.com/the-omega-institute/trureturing-experiments/blob/c5342997335397e690865a3ae142f3cf61ca51cb/experiments/quantum-geometry/folded-singlet-herald-transport.md#L2150-L2169)

```bash
set -euo pipefail
checker="$PWD/folded-singlet-cap1293-single-cylinder.py"
work=$(mktemp -d)
pin=c5342997335397e690865a3ae142f3cf61ca51cb
url="https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments/$pin/experiments/quantum-geometry"
archive=replay/folded-nine-symbol-inputs
grid=replay/folded-singlet-cap1293-seven-feasible-grid
cd "$work"
for path in \
    folded-singlet-herald-transport.md \
    replay/folded-singlet-charged-nine-symbol-tolerance.{cpp,py} \
    "$archive"/{inputs.tar.gz,archive-sha256.txt,input-sha256.txt} \
    "$grid"/{support-output.cpp,support.in,certificate.in} \
    replay/folded-singlet-cap1293-seven-feasible.bin.gz
do
    curl -qfsSL "$url/$path" -o "${path##*/}"
done

sha256sum -c archive-sha256.txt
tar -xzf inputs.tar.gz
sha256sum -c input-sha256.txt

c++ -std=c++17 -O3 folded-singlet-charged-nine-symbol-tolerance.cpp -o prefix
./prefix 9 3 1293 10 16 frontier3.tsv root-input.tsv dispatch-risk.tsv > prefix.out
c++ -std=c++17 -O3 support-output.cpp -o repair-support
./repair-support 1290 0 2 support.in < certificate.in > repair-support.tsv

python3 -IB "$checker" \
    folded-singlet-herald-transport.md folded-singlet-charged-nine-symbol-tolerance.py \
    dispatch-risk.tsv repair-support.tsv folded-singlet-cap1293-seven-feasible.bin.gz \
    > exact.json
printf '%s\n' '431b68934b3dbb6a3a3d7092a8b93eca15118f87871af3d66bcfb1488939a684  exact.json' |
    sha256sum -c -
```

The checker pins the entire five-input byte sequence through per-file SHA-256 checks. It compares the 32,001 horizon-1291 cells with the packed grid and authenticates all 32,001 horizon-1292 cells against the landed R217 checker. The generated dispatch and support capture digests are `a3583257eb6d8cdbaf2956b8bf665d2b2d54facb8fae6a07e168f939029c2494` and `b923aa39125fc97cceeb3d6609d42b4a6137e18babdc2ef79bd144a9d897aaa4`. The exact arithmetic starts from the registered row families, directed terminal seed and R137 leaf enclosures above. It checks the weighted folds, rational chords, census and charged witness size.
