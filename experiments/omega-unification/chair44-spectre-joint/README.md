# Shared Chair44 and Spectre slot histories

This note supports the shared six-bit input paragraph in Chapter 15 of *OMEGA Unification*. Each frame selects two three-bit slots. Chair44 reads the address from low digits upward and keeps the candidates specified by [its child maps](https://github.com/the-omega-institute/trureturing-experiments/blob/7ca6e7baf2287cb36fe2e171a7668a0706ce389c/experiments/quantum-geometry/ch30-s09-notes/chair44-central-count-transfer.md). Spectre starts at a single tile and follows the two slots in input order. The two wirings `(0,1,0)` and `(7,6,7)` specify the two Mystic slots and the vacancy. A history is retained if the Chair44 candidate set still has more than one member and the Spectre path reaches no vacancy.

The program builds the transition by reversing the digit string. Chair44 updates an image of its candidate set, while Spectre updates the preimage of the possible terminal types and checks that the single-tile root belongs to the result. Reversal preserves the total central count, since each frame contributes the number of common 1-bits of its two slots. Direct two-frame enumeration in the original order verifies the convention on all 4096 words.

Both wirings have the same survival counts $1,63,362,1473,5725$ at depths 0 through 4, and the same exact count series
$$
G(y)=-\frac{12y^5-114y^4+180y^3+122y^2-55y-1}
{(y-1)(4y-1)(y^2-3y+1)}.
$$
Therefore the mean waiting time until the first reader stops is $G(1/64)=10909873/5248320$. After two frames, shared input gives survival probability $362/4096$. Independent inputs give $400\cdot3905/4096^2$, larger by $4953/1048576$.

If a frame with central count $k$ gets the additional weight $z^k$, the two lowest positive poles of the two reduced generating functions occur at $(3969/64)^{1/3}$ for wiring `(0,1,0)` and $(\sqrt{249}-1)/2$ for wiring `(7,6,7)`, respectively. The nonnegative history weights make the first positive pole the radius of convergence. Thus equality of the waiting-time distributions still permits different lattice-index series. The optional first-zero complex values are a calibration using the book's classical RH input. Tile positions would require a placement map in addition to the slot tables.

## Replay

Use Python 3.10 or later, `sympy==1.14.0` and `python-flint==0.9.0`. Save the [Chair44 JSON at commit d90313a](https://raw.githubusercontent.com/ioannist/six-birds-tiles/d90313a717994936f254990f88d2624bbcce5bcd/certificates/candidate_certificate.json) locally as `chair44.json` and run `python3 -B joint_slots.py chair44.json`. The program checks the input SHA-256 `44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2` before reading it. The archived code comes from the [original joint calculation](https://github.com/the-omega-institute/trureturing-books/issues/6142#issuecomment-7372485252).
