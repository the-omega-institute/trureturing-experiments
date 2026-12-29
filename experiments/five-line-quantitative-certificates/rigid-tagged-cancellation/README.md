# Actual tagged batching and signed defect cancellation

Companion to the source-theory theorem on rigid tag lists, direct-product signed defect cancellation, and exact positive multiplier/face-lattice transfer.

Run `python tagged-cancellation-replay.py` with Python 3, NumPy, and SymPy. All decisions use exact integer or rational arithmetic. The literal signed checks use anchored paired-rectangle lattices and exact residual Hermite normal form, with guarded integer elimination. The tag-menu check enumerates independent exact simplex certificates for nonzero off-diagonal balancing. No floating point decisions are used.

Expected: 1,600 literal signed membership checks; 78 ambient cycles, 209 direct positive count checks, 68 originally nonsigned and 78 minimal-face denominator controls. In 325 distinct-slot cyclic tag menus, 139 are rigid and 40 are induced. Tensor extraction sizes 1,2,6,12; pooled-tag counterexample, positive count product 3²=9 and 6²=36, mixed periods 2 and 3 with exact lcm 6. All assertions pass.

The general proof is written, not a claim of native Lean formalization. The actual protected signed criterion is `TwistedOrderCompletion.lean` blob `af922f5b7bf9defa6e1367f3b001f8e8f683de47` in trureturing. Known tri-colored sum-free growth rates are credited in the source theorem; this replay tests the transfer and does not claim a new cap-set bound.
