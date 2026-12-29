# Constructive universality of four-face multiplier semigroups

Companion to the source-theory theorem realizing every nonzero additive submonoid of the natural numbers, and every denumerant for a finite positive generator multiset, as literal four-face completion multipliers/counts of an actual signed target in a finite class-two group.

Run `python multiplier-universality-replay.py` with Python 3 and SymPy. The checker uses exact modular group operations, BFS double-coset orbits, literal four-word table pushes and signed lifts, direct allocation enumeration, and exact rational interpolation. No floating point decisions are used. Large group orders are represented by modular operations rather than full multiplication tables.

Expected final totals for 18 generator multisets: [7200, 4378, 822, 2219, 160987, 17, 142, 918] (group-operation checks, literal orbit sites, subgroup intersection controls, integer tables, raw uncompressed assignments, raw panels, residue interpolation checks, coefficient tests). All assertions pass.

The universal proof is written, not a new native Lean module; it attaches the actual signed four-face supplier `TwistedOrderCompletion.lean` (protected blob `af922f5b7bf9defa6e1367f3b001f8e8f683de47`) and supplies a direct signed table. The stated denumerant and minimal Ehrhart quasiperiod are exact structural consequences, not finite-sample estimates.
