# Directed prime slab numerics

The prime slab CPU experiment and returned GPU records use the native
`evaluate(C,D,q0,q1)` in the foreground Python process. The extension uses
exact rational arithmetic for endpoint distances and clipping in all six
coordinate orders. The pinned python-flint 0.8.0 supplies the outward
Arb operations in the caller's current precision.

The tests compare the scientific tier of every retained node in the
three (2,3,q) archives, including the scaled bound, and the eight returned
(5,7,11) GPU records. Verus checks the weight, feasibility and nearest-endpoint
decisions from exact comparisons.
