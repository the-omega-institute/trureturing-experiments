# Adjacent-level signed orbit energy and stronger norm ceilings

Exact integer replay of the signed-measure orbit formula and global factor-two/energy bound, for the conditional depth-one resonant class model. Fixed small primes test the literal arithmetic only; these do not assert any actual Wall–Sun–Sun prime.

Run:
- `node signed-orbit-energy-replay.js`
- `python3 orbit-energy-independent-replay.py`

Author PASS: ten fixed panels; 4,568 signed unit cells/reflection checks; 378 coarse identities; 474 scaling checks; 39 orbit energies, 23 even-subgroup zeros; four power-of-two equalities; ten Möbius versus full Ramanujan energies; 31 local grades; ten strengthened norm and closed support bounds; seven uniform p>=7 inequalities.

Independent EXIT0: eight fixed panels; 952 signed cells; 112 refinements; 29 orbit energies; 17 even zeros; eight direct Ramanujan and closed identities; five uniform bounds.

Separately, this PR adds one-line signed-second-argument robustness in the earlier §24 JS gcd helper. The prior actual call gcd(a,m) already took positive m=p−1 and correctly normalized signed a. Both original and robustified scripts independently reran identical six-panel results; the earlier proof and receipts are unchanged.
