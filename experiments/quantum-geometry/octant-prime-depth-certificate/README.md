# Finite prime appearance depths in the octant subdivision

The target is the bound \(d(p)\le\lceil\log_4(3p-2)\rceil+4\) for every prime \(p<56{,}189{,}339\). Here \(d(p)\) is the first depth at which \(p\) divides a vertex's squared Euclidean norm. The program tracks ordinary divisibility. [Book issue #9433](https://github.com/the-omega-institute/trureturing-books/issues/9433)

## Integer enumeration

Start at the three coordinate unit vectors. Each corner child retains its corner and uses the two adjacent edge sums. The central child uses all three sums, with each sum indexed by the opposite corner. Walking this tree enumerates the primitive edge-sum subdivision used in the book. A norm is saved at the layer that produces it, and the bitmaps are accumulated in ascending layer order.

Simultaneous permutations of the coordinates and corner labels leave the initial cell fixed, commute with both child rules, and preserve the squared norm. Each orbit of address words has a representative whose first appearances of the corner labels are in the order \(1,2,3\). Enumerating these words suffices to recover the full norm set at each depth. The replay lists the canonical prefixes through depth four and assigns prefix \(i\) to shard \(i\bmod s\) for \(s\) shards. Earlier layers are shared by the shards.

At depth \(L\), the maximum squared norm is \(X_L=(4^L+2)/3\). The squared norms have residues 1 or 2 modulo 4, so each bitmap stores those two slots in every consecutive block of four integers. With depth cap \(D\), the replay tests a prime against the bitmap at
\[
D_p=\min\!\left(D,\ \lceil\log_4(3p-2)\rceil+4\right).
\]
It uses integer powers of four for the ceiling and scans integer multiples of \(p\) through \(X_{D_p}\). A match is sufficient for the requested bound, including for primes whose deadline exceeds the depth cap. Each shard stores a coverage bit per prime in ascending order. The verifier checks the full set of shard indices and the prefix counts, combines the coverage bits, and reports the first uncovered prime if any.

## Replay

Run from the repository root with a C++20 compiler and Python 3.10 or later.

```sh
replay_dir=experiments/quantum-geometry/octant-prime-depth-certificate
c++ -std=c++20 -O3 "$replay_dir/replay.cc" -o /tmp/octant-prime-depth-replay
python3 "$replay_dir/smoke_test.py" /tmp/octant-prime-depth-replay
```

The shallow cross-check compares every coverage bit with a separate unreduced tree enumeration through depths five and eight, including cases with uncovered primes. It also checks the published set of ten squared norms at depth three and checks that incomplete and duplicate shard sets are rejected.

For the full replay, use sixteen independent workers with `SHARD_INDEX` from 0 to 15. Each worker builds the same checked-out revision and runs the following command, using its own working directory. The bitmaps through depth seventeen take about 456 MiB per worker.

```sh
/tmp/octant-prime-depth-replay 56189339 17 16 "$SHARD_INDEX" "shard-$SHARD_INDEX.bits"
```

Collect the sixteen files from the same revision and invocation and run the verifier. An exit status of zero certifies coverage over the configured range. Status 1 reports an uncovered prime, and status 2 reports a malformed or incomplete set of files.

```sh
python3 "$replay_dir/verify.py" 56189339 17 16 shard-*.bits
```

The recorded checks currently cover the depth-five and depth-eight comparisons. The full sixteen-worker result is pending.
