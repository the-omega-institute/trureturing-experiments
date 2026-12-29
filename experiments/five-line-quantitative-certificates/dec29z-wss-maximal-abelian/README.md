# WSS §44: exact finite norm obstruction and maximal abelian subfield

Written theorem and exact synthetic controls for the conditional golden depth-one nonfinal cyclotomic contact boundary of §43. This does not assert an actual Wall–Sun–Sun prime. Run:

```sh
node replay.js
```

The program uses BigInt and direct modular determinants of polynomial multiplication, with unit pivots, to compare the norm defect against the logarithmic derivative and p-chain orbit sums. Additional finite generator, diagonal order and scalar Hensel preparation controls check the complete conductor classification. All cases are synthetic Eisenstein boundary polynomials, not actual golden exceptions.

Expected counts: 17 profiles, 119 unit norms, 9 nonzero and 8 zero chain obstructions, 552 chain coordinates, 51 direct linear-resultant controls, 17 uniformizer norm checks; 8 full conductor profiles, 424 norm generators, 80 additional norm controls, 48 diagonal order checks, 8 preparation controls. Independent mathematical review and exact replay PASS. The actual signed readout and sufficient precision are proved in source-theories §44. No native Lean claim.
