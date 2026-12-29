# Explicit determinant conductor and radial multiplier threshold

Companion to the independently audited written source theorem deriving a degree-independent threshold for actual four-face positive multiplier sets.

Run `python uniform-conductor-replay.py` with Python 3 and SymPy. Exact projected maximal determinants, lattice HNF, finite quotient shortest-word BFS, all generating facet covectors, and constructive nonnegative coefficient vectors are checked without floating point arithmetic.

Expected final totals for 27 panels: [318, 177, 199, 61, 109] (explicit conductor lifts, radial constructions, period checks, interior targets, independent bases). Includes actual half-law minimal faces, and a C4 12-column submenu with rank 10, D=8, I=2, J=4; all quotient residues are exercised. Arbitrary submenus are used only as their own generated cones. All assertions pass.

The theorem gives the sufficient threshold rD(r+I−2) and the rank-only bound r·2^r·(r+2^r−2), not a claimed optimal threshold. The generic conductor idea is classical and credited in the source; the explicit determinant construction is proved directly. No native Lean landing is claimed.
