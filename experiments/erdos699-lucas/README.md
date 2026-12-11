# Erdős 699 finite Lucas reduction

Run `trureturing-erdos699-lucas` to repeat the finite computations recorded in the i=3 research note. For each of 61,009 pairs through row 500, the program computes a Pascal row modulo C(n,3) and takes the gcd. It then enumerates the 14,893,045 reduced candidates through row 2,000,000 and checks that an odd prime divides both coefficients.

The production function `policy::digit_fits` checks whether every base-p digit of j fits within the corresponding digit of n. Verus verifies that the function returns the recursive digit predicate and terminates for every u32 pair and base at least two. The caller supplies prime bases from a smallest-prime-factor sieve and uses Lucas' theorem to interpret the digits. The evidence covers the finite ranges in the note.

[Original checker](https://github.com/the-omega-institute/trureturing/blob/5a0204a09ccbb0090325289a099b0c9c8592f039/tools/scripts/agent/openproblem/erdos699-i3-lucas-reduction-check.py) · [Research note](https://github.com/the-omega-institute/trureturing/blob/353522457fc36e43ecc562d0c6b93c99110e5844/Library/notes/codex2026erdos699i3.md)

[Original programs, reproduction commands and references](author/README.md)
