# RT: unbounded number of exact recovery-dual product contacts

For arbitrarily many shared physical sources, the companion exact theory constructs two rows with opposite integer branching orders. At the exact optimal rational cap loss t, every maximizing product-law certificate must use at least binom(N,2) distinct product contacts on EACH row. The exact sharpened optimal law uses exactly binom(N,2) contacts per row (no singletons); a rational-coefficient quadratic fixed point fills all diagonal masses. This is a non-diagonally-symmetrizable family, in contrast to the two-contact bound for symmetrizable rows, and is not unrestricted RT.

Run the independent replays with Python and Node:

```sh
python3 author_replay.py
node independent_replay.js
python3 sharp_count_replay.py
node sharp_count_independent_replay.js
```

Author Fraction controls: N=3..40, 38 cases, 21,318 pair factors, 44,270 price/route checks, 760 exact residual identities, 817 positive-price closures. Independent BigInt controls: N=3..28, 26 cases, 52 rows, 7,306 pair-factor/price checks, 806 positive residuals, 403 exact caps, 403 seed closures and 26 exact global dual equalities. Sharp count Fraction replay N=3..50 verifies 48 profiles, 19,552 noncycle factors, 1,272 fixed-point boxes and 96 exact rational quadratic endpoint signs. Independent sharp BigInt replay PASS N=3..18, 16 profiles, 800 noncycle factors, 168 invariant boxes, 168 integer Möbius compositions, 16 positive determinants, 32 strict quadratic endpoint signs. Independently audited sharp proof PASS. The written universal proof is separate from finite replay coverage. Caps are rational remaining-source-cap inputs, not an asserted unit-budget private singleton realization.