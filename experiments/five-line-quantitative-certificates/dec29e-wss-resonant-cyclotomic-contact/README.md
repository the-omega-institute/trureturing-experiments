# Resonant class-jump cyclotomic contact controls

Exact synthetic integer and polynomial-basis arithmetic for the conditional depth-one Eisenstein resonant class model: p odd != 5, degree (p−1)p^s. The scripts test root-pair distances, the exact piecewise inverse of the class jump, sharp excluded contacts, lower-root power thresholds, and trace/norm congruences. No actual exceptional Wall–Sun–Sun prime is asserted.

Run:
- `node resonant-cyclotomic-replay.js`
- `node resonant-contact-independent-replay.js`

Author replay PASS: 5,042 literal root distances; 529 abstract perturbations/inverse grades; 70 constructed cyclotomic uniformizers and exact product grades; 191 no-tie contacts; 192 lower-root power thresholds; 175 trace and 25 determinant norm congruences; 7 exact top-endpoint classifications. Independent replay PASS: 2,180 ordered root distances, 42 product/nearest grades, 204 exact inversions and 230 strong trace congruences. Finite replay checks formulas, not field containment independently of their proof.
