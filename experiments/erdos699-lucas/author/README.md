# Erdős 699 binomial common-prime checks

Run the commands from this directory. The symbolic commands use SymPy 1.14.0. The Hermite prime-gap option also uses NumPy 2.0.2 and sieves to 2³¹. The high-carry search reports measured elapsed seconds. The [original C++ sieve](../../erdos699-prime-gap/author/README.md) independently checks the prime-gap result.

| Reproduction command | Original investigation |
| --- | --- |
| `python3 erdos699-binomial-gcd-check.py 400` | [Source](https://github.com/the-omega-institute/trureturing-tools/blob/1e14271f6bbf7b7ed8136a36039f760a42dd73b8/tools/scripts/agent/openproblem/SCREENED-OUT.md) |
| `python3 erdos699-cubic-obstruction-check.py --nmax 200 --symbolic` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-discriminant-continuation-check.py --nmax 100 --symbolic` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-dyadic-height-ceiling-check.py --nmax 200 --amax 80 --symbolic` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-midpoint-elliptic-check.py --nmax 160 --symbolic` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-quartic-cancellation-check.py --nmax 160 --derivative-nmax 80 --symbolic` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-hermite-bound-check.py --nmax 70 --symbolic --gap-controls --prime-gap` | [Source](https://github.com/the-omega-institute/trureturing-source-theories/blob/a5694b06959bfc1b95b12ff16f1b7d632046e70b/docs/develop/theory/ERDOS_699_BINOMIAL_COMMON_PRIME.md) |
| `python3 erdos699-quartic-cancellation-check.py` | [Source](https://github.com/the-omega-institute/trureturing/blob/353522457fc36e43ecc562d0c6b93c99110e5844/Library/notes/bugeaud2017sparts.md) |
| `python3 erdos699-i3-lucas-reduction-check.py` | [Source](https://github.com/the-omega-institute/trureturing/blob/353522457fc36e43ecc562d0c6b93c99110e5844/Library/notes/codex2026erdos699i3.md) |
| `python3 erdos699-highcarry-search.py --amax 32` | [Source](https://github.com/the-omega-institute/trureturing/blob/353522457fc36e43ecc562d0c6b93c99110e5844/Library/notes/codex2026erdos699i3.md) |
