# Open-boundary bond-two MPS at five sites

All state vectors and density matrices are raw, with no division by the global norm until the Schmidt calculation. The left boundary is a bilinear row. The basis orders are lexicographic words and row-major matrix units `00,01,10,11`. The frozen source and its formula conventions are recorded in [FROZEN-SIGNATURES.md](FROZEN-SIGNATURES.md).

## The 13 real coordinates and the minimal generic window

The eight complex core entries and four complex boundary entries give 24 real parameters. Virtual similarity has eight real dimensions. In row/column notation its action is `Aᵢ ↦ G Aᵢ G⁻¹`, `ℓ ↦ ℓ G⁻¹`, `r ↦ G r`. The homogeneous site rescaling `Aᵢ ↦ λ Aᵢ, r ↦ λ⁻⁵ r` has two real dimensions, and the overall unit phase on `r` has one. The actions have a trivial joint stabilizer at the integer witness. A nonzero trace fixes the scale, commutation with the spanning products forces the virtual similarity to be scalar, and the nonzero boundaries fix the scalar and phase. This gives the local count `24 − (8+2+1) = 13`, including the positive norm scale of the raw density.

The 13-coordinate chart at the witness has `z = (-3,1,1/2,-1/2,2)`, zero imaginary core entries, `σ = 6400`, and `η = 17/5`. The certificate reconstructs these from the actual prefix density using the upstream contraction and inverse transfer. With the right boundary `(1,η)`, the forward density is polynomial in the 13 coordinates after multiplying by `σ`. Exact differentiation of this density gives rank 13 with a nonzero 13-by-13 minor. Independent exact differentiation in all 24 raw parameter directions also gives rank 13. The upstream rational chart retraction composes with the forward map to give the identity locally. Thus the 13 observed quotient invariants themselves have real differential rank 13 on the raw parameter space, by the chain rule. The minor and pivot indices are in [PYTHON-VERIFICATION.log](PYTHON-VERIFICATION.log).

A positive semidefinite Hermitian matrix of size `d` and rank 2 has a real `4(d−2)`-dimensional choice of image and a 4-dimensional positive Hermitian form on that image. The rank-two stratum therefore has dimension `4d−4 = d²−(d−2)²`. The lower-rank strata have smaller dimension. At prefix lengths 1 through 4, the ceilings are 4, 12, 28 and 60. Two sites cannot continuously encode a 13-dimensional local chart in the 12-dimensional rank-two stratum. The exact rank-two condition holds locally at the integer witness. Three sites suffice on the upstream nondegenerate observable locus, so three is the sharp generic prefix length. For interiors with a nonempty environment on both sides, the upstream interior theorem applies to the generic three-site window. The prefix dimension bound uses one virtual cut. An interior density can have rank four, as in the integer witness.

- Explicit length-five two-site collision. Take `A₀ = [[-2-2i,-1],[1+i,i]]`, `A₁ = [[0,1-2i],[0,1-2i]]`, `ℓ = (i,1)`, and `r = (1,-1)ᵀ`. Conjugate all entries for the second state. Both meet the upstream observable chart using `e_000`, with spanning determinants `-560 ± 1920i` and transfer determinant `1000`. The shared two-site density in word order `00,01,10,11` is
  ```text
  [[104000,-12000,-46000,-12000],
   [-12000, 32000,-10000, 32000],
   [-46000,-10000, 28000,-10000],
   [-12000, 32000,-10000, 32000]]
  ```
  The `(000,001)` entry of their three-site densities equals `-4000 ± 7000i`. Since a unit phase keeps every density fixed, the states are phase-inequivalent.

## Four integer cores

| Two-site spanning | Transfer injective | Core | Spanning rank / determinant | Transfer rank / determinant | Dual determinant |
|---|---|---|---:|---:|---:|
| true | true | upstream integer witness | 4 / 16384 | 4 / 256 | 256 |
| true | false | Cluster | 4 / −4 | 2 / 0 | 0 |
| false | true | diagonal | 2 / 0 | 4 / 90 | 90 |
| false | false | GHZ | 2 / 0 | 2 / 0 | 0 |

The upstream integer witness uses `A₀ = [[1,2],[3,4]]`, `A₁ = [[5,6],[7,8]]`, `ℓ = (1,0)`, and `r = (1,2)ᵀ`. The transfer and its dual have characteristic polynomial `(λ+4)(λ³−198λ²−536λ+64)`. Their eigenvalues are −4, approximately −2.78402761590242, 0.114557923285489 and 200.669469692616931. The last is the spectral radius. The output includes the exact 32 amplitudes, the rank-two prefix, and the rank-four interior density. Probe `v=e_000` gives a nonzero minor `74622067712168992699842560` and a nonzero five-factor chart product. The canonical core satisfies `2 Cⱼ U = U Aⱼ` with `U=[[1,2],[5,6]]`, determinant −4. The original tuple of traces, determinants and mixed trace is `(5,−2,13,−2,69)`, recovered from the canonical core after restoring the scale by doubling. The canonical transfer determinant is 1.

The original and canonical left and right Gram matrices pass the strict Sylvester inequalities at every step 1 through 5. For the general propagation, a common right kernel vector of the two site matrices is killed by each two-letter product. The products span the identity, so that vector is zero. Applying the same argument to adjoints, whose products are the adjoints of the products in reverse order, gives the trivial common kernel of the adjoints. For `X ≻ 0` and nonzero `v`, at least one term `(Aᵢ* v)* X (Aᵢ* v)` is positive. This proves that transfer preserves strict positivity. Using `Aᵢ v` proves the same for dual transfer. Induction applies once each initial one-step Gram is strictly positive.

The Cluster core uses `A₀=[[1,1],[0,0]]`, `A₁=[[0,0],[1,−1]]` and `ℓ=(1,1)`. The transfer sends each of the last-site boundary projectors for `r=(1,0)ᵀ` and `r'=(0,1)ᵀ` to the identity at one step. Hence all four proper prefix densities coincide, while the overlap is zero and both squared norms are 32. On a diagonal input the transfer sends `diag(x,y)` to `(x+y) I`. The characteristic polynomial is `λ³(λ−2)`, so its eigenvalues with algebraic multiplicities are `(2,0,0,0)`. Its first core matrix has rank one, forcing the first slice determinant factor of the chart to vanish for every three-site probe.

To isolate the transfer premise, take the separate integer core `A₀=2B`, `A₁=B diag(4,−1)` with `B=[[1,1],[1,2]]`. The site sum and both site matrices are invertible. The spanning determinant is 20000. The transfer eliminates both off-diagonal entries before conjugating by `B`, so it has rank two. Choose `ℓ=(1,0)` and `r=(1,±1)ᵀ`. The two states collide at three sites and their overlap has strictly smaller modulus than their common squared norm. Their common `e_000` probe makes every factor of `chartPoly` nonzero, while the reconstructed transfer has rank two. This collision persists if injectivity is removed from the observable chart hypothesis.

The commuting diagonal core `(I,diag(1,2))` with both boundaries equal to ones has transfer eigenvalues `(2,3,3,5)`. Every probe tensor is permutation symmetric in its three physical letters. Consequently the first and third columns of the three-by-three minor are negatives of each other, so both the minor and chart vanish for every probe at length five. The GHZ core `(E₁₁,E₂₂)` with `ℓ=(1,1)` and `r=(1,±1)ᵀ` has spectrum `(1,1,0,0)`. The two states are orthogonal and both three-site prefix and three-site interior densities are `diag(1,0,0,0,0,0,0,1)`.

## All four Schmidt cuts

Write `L_k = (dualTransfer)^k(ℓ*ℓ)` and `R_{5−k} = transfer^(5−k)(r r*)`. The nonzero squared Schmidt coefficients of the normalized state are the eigenvalues of `L_k R_{5−k} / T`, where `T = ||ψ||² = 506752092064` for the integer witness. The two eigenvalues are exactly `(1 ± sqrt(1 − 4D/T²))/2`, with `D = det(L_k R_{5−k})`. The small coefficient and entropy columns are rounded for display. The large coefficient is one minus the small one.

| Cut | Exact D | Small squared Schmidt coefficient | Entropy in bits |
|---|---:|---:|---:|
| 1–4 | 5717880111212003328 | 0.0000222665849984 | 0.000376248264927 |
| 2–3 | 2401959925516337152 | 0.00000935359839076 | 0.000169755982016 |
| 3–2 | 2431363827931283456 | 0.00000946810275675 | 0.000171667888755 |
| 4–1 | 2300951328125681664 | 0.00000896025197823 | 0.000163172620575 |

Every cut has Schmidt rank exactly 2 and entropy strictly below 1 bit. Each Cluster cut has exact squared Schmidt coefficients `(1/2,1/2)` and entropy exactly 1 bit, for either last-site boundary.

## Reproduction

The numerical certificate uses one FLINT thread, independently evaluates Arb at 256 and 320 bits, and verifies 16 strict interior containments and 25 coincident exact dyadic point pairs. The transfer roots are certified by sign-changing dyadic brackets for the real cubic factor. The Schmidt evaluations use exact rational discriminants and Arb square roots and logarithms. The arithmetic certificate uses Lean 4.35.0 with zero explicit imports and `decide +kernel`. The theorem `cycle23_open_mps_quotient_witness_check` has an empty axiom audit.

Run `bash replay.sh` with the specified toolchain. `CYCLE23_PYTHON` and `CYCLE23_LEAN` can select equivalent local binaries. The two verification logs and `SHA256SUMS` are generated from the six input files. The bibliography audit and frozen-source excerpts are captured inputs for an offline replay. The manifest lists all files apart from itself.
