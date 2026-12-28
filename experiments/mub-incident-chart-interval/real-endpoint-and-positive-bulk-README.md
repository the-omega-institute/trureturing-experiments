# Real covariance endpoint margin and positive same-handed bulk

These are exact directed fixed-grid covering certificates for the actual normalized arbitrary-twist Incident chart, using the physical Fourier coefficients and affine twist equations in the source-theories manuscript MUB_RELATIVE_MEAN_ELLIPSE §§20–23. They complement the single-zero bound in [source #1445](https://github.com/the-omega-institute/trureturing-source-theories/pull/1445) and [experiment #4047](https://github.com/the-omega-institute/trureturing-experiments/pull/4047).

## Real endpoint
The first actual normalized covariance C is ±1, with canonical means a+C b=1 and common cyclic relabel p=-1. The other has |E|≥1/200. Two charts cover it: mode0 |E|≤63/65 via direct covariance/phase Cayley variables, mode1 |E|≥63/65 via mean circles and all three exact cubic branches. No profile can keep all six affine squared Fourier residues within 1/2 of 6.

```sh
g++ -O3 -ftrapv -std=c++17 real-endpoint-margin-check.cpp -o /tmp/mub-real-endpoint
{
  for c in -1 1; do
    for e in -1 1; do
      for t in -1 1; do
        for h in -1 1; do echo "0 $c $e $t $h 48 100000000 500"; done
        echo "1 $c $e $t 1 48 100000000 500"
      done
    done
  done
} | xargs -P 4 -n 8 /tmp/mub-real-endpoint
```

The last parameter is tolerance in integer millimass units, 500 exactly 1/2. Mode1 dummy h sign is ignored; it covers all cubic roots. Author full replay EXIT0, all 24 branches, 28,017,540 nodes, 14,008,782 rejected leaves; maximum depth35, zero unresolved and stacks empty.

| Mode | C sign | E sign | T sign | h.real sign | Nodes each | Max depth |
|---:|---:|---:|---|---|---:|---:|
|0|-1|-1|both|both|514121|27|
|0|-1|1|both|both|647391|27|
|0|1|-1|both|-1|1419127|30|
|0|1|-1|both|1|2889307|32|
|0|1|1|both|-1|2488763|35|
|0|1|1|both|1|3830903|30|
|1|-1|-1|both|dummy|2693|18|
|1|-1|1|both|dummy|36807|29|
|1|1|-1|both|dummy|118915|28|
|1|1|1|both|dummy|899231|35|

Independent nonauthor proof/code audit PASS; independently executed existing compiled binary for three branches (mode,C,E,T,H)=(0,-1,1,-1,-1), (0,1,-1,-1,-1), (1,1,-1,-1,1), matching all respective nodes, depths, reasons, and EXIT0. The other 21 branches are author replay only. Binary SHA256 for that partial replay 340668060b080a7c94449e3e9dd58a37fd6aa45d0554671058b302b12a32cafc. The physical perturbation argument yields max(|C|,|E|)<1−1/2,000,000 on the actual arbitrary-twist chart, not unrestricted MUB6.

## One four-real-coordinate bulk branch
Normalized coordinates C,E≥0, T≥0, Re h≥0, |E|≤|C|, C≥1/250, C,E≤63/65; p lies in the principal 60-degree sector, covered by the closed Cayley interval ±27/100. Offsets nonnegative, S≥0. This branch is excluded at exact (zero residual) relative masses.

```sh
g++ -O3 -ftrapv -std=c++17 positive-bulk-check.cpp -o /tmp/mub-positive-bulk
/tmp/mub-positive-bulk 1 1 1 1 56 200000000
```

Author replay EXIT0: 58,305,207 nodes, max depth40, zero unresolved, stack0; leaf reasons 226477 domain, 873127 physical, 28053000 affine (29,152,604 total). Independent proof/code review PASS; full 58M checker was not independently rerun due resource constraints. Other sign branches and the remaining cap are not claimed.

Both checkers use integer/2^26 directed interval endpoints, exact 128-bit arithmetic with checked narrowing and assertions, sign-aware floor/ceil, integer square comparison, and closed bisection. Floating-point proposals for square/cubic roots are verified by exact integer comparisons and do not determine acceptance. No approximate optimization or tolerance is used for the positive bulk. Neither checker is a Lean kernel proof or a complete MUB6 theorem.
