# Regional fixed-mask PPT exclusion at width 1/10200

Let ρ be a real symmetric trace-one state on ℝ⁵ ⊗ ℝ⁵. Require ρ and its Bob partial transpose to be positive semidefinite and tr(ρ²) ≥ 49/625. The same state supplies all 400 rank-one product-projector readings formed from the vectors (e_i+s e_k) ⊗ (e_j+t e_l)/2, with i<k, j<l and signs ±1. About 1/25 the closed half-widths are 1/10200 on the registered 48 wide ports and 1/20400 on the other 352 ports. Dividing the projectors by 16 gives center 1/400 and half-widths 1/163200 and 1/326400. The canonical mask digest is 0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30.

Write 25ρ=I+V+X using the traceless Bob-even and Bob-odd parts under Γ(C)[ij,kℓ]=C[iℓ,kj]. The PSD pencils are I+V±X, and F₀+‖X‖²_F≥24. Set M=25/10200, F₀=‖V‖²_F, E₀=⟨V,(S_A⊗S_B)V⟩ and F_B=⟨V,(I⊗S_B)V⟩. Here S_A and S_B are the registered local frame operators for the real pair projectors. In units of M² use the inherited caps 123, 129, 371, 371, 1266 on F₀, E₀, E₀+2F₀, E₀+2F_B, 7E₀+3F_B, respectively. Use the single closed strip 449/4≤F₀/M²≤225/2 and X²≼zI with the projected geometry and trace budget in the calibration experiment. For its rational h,d,g define t=(δ−h)/(d−h) and w=v√(2(δ−h)/g). [Calibration proof](flat-product-four-port-calibration.md#simultaneous-product-bound)

## Closed region and surviving boxes

The excluded rectangle in (t,v) is [2499/2500,1] × [1933/2000,9671/10000]. Its normalized area is 3/12500000 and its (δ,v) area is 3(d−h)/12500000. It contains R150's [9999/10000,1] × [9667/10000,2417/2500] and has 24 times its area. All pairs of consecutive edges from the two lists below give the eight closed cells.

- t edges are 9996/10000, 9997/10000, 9998/10000, 9999/10000 and 1.
- v edges are 1933/2000, 495/512 and 9671/10000.

Both depth-19 parents used for the regional cut remain open under the inherited selected-column and product-overlap cover at width 1/10200. Starting on [0,1]², split t and v alternately at midpoints, with 0 denoting the lower child and 1 the upper child. Paths 1111111110111111101 and 1111111110111111111 end at [1023/1024,1] × [247/256,495/512] and [1023/1024,1] × [495/512,31/32], respectively. The replay verifies every prefix of both paths and locates both as actual unresolved leaves of the full depth-19 replay on the target strip. It also tests each tile for containment in its parent. Each tile also stays unresolved when directly evaluated by the inherited comparison alone. The product partition includes the outer edges, vertices, and the shared boundaries. Exact cell areas sum to the rectangle area in both coordinate systems.

The inherited cover on this strip contains 102 excluded leaves and 54 unresolved leaves. The two parent intersections with the certified region have four tiles each. Each parent has two residual closed rectangles.

| Parent suffix | Residual closed rectangles in \( (t,v) \) |
| --- | --- |
| 101 | \( [1023/1024,2499/2500]\times[247/256,495/512] \), \( [2499/2500,1]\times[247/256,1933/2000] \) |
| 111 | \( [1023/1024,2499/2500]\times[495/512,31/32] \), \( [2499/2500,1]\times[9671/10000,31/32] \) |

For each parent, cutting horizontally and vertically at the patch endpoints gives a closed partition with disjoint interiors. The residual boxes retain the shared edges. The replay checks the full midpoint tree and verifies that the inherited excluded area, newly excluded area and residual area sum to the original strip area in \((δ,v)\) coordinates. The four residual boxes together with the other 52 unresolved leaves give 56 boxes to consider on this strip.

The registered width cover has 58 closed \(F₀/M²\) strips with endpoints 0, 108 and \(i/4\) for \(436≤i≤492\). A full strict lower bound \(m_*>1/10200\) requires the exclusion of every remaining box across all 58 strips. If that cover closes, continuity of the weighted width and compactness of the real trace-one PPT purity-floor set give strictness. For a feasible state in the floor model, radial mixing with \(I/25\) preserves PPT, reduces the purity continuously to \(49/625\), and scales every deviation by the same factor. The floor and exact-purity minimum widths therefore coincide.

## Uniform rational inequality on each tile

Use R150's proof with the cell endpoints supplying all outward bounds on the 10⁻¹² root grid. Normalize Y=X/√z. Use the same rectangle and wing decomposition, with rectangle R, wing T, matched wing T′, other rectangle wing W_R, and orthogonal rectangle output N including N_λ. Set e=‖P_N Y|_R‖²_F, γ=‖P_{N_λ}Y|_R‖²_F, j=‖P_{W_R}Y|_T‖²_F and g₂=‖P_{N_λ}Y|_T‖²_F. Let K be the physical wing isometry coefficient and let k be its cell lower bound. Oddness of Y under the weak-index transpose and the selected-column Gram bound retain j+γ≤e≤e₊ and the inherited cap on j. The simultaneous product and signed wing inequalities give g₂≥p−γ and 2K²≥2k²+Gγ, where p is the cell's product lower bound and G is the signed wing gain. The disjoint outputs give 2K²+j+g₂≤L_T/z. With the present feedback bound U on αL_R+L_T, α=13/5, and y=max(0,2z−U+αR₋), these imply

```text
H = 2 - p - 2k² - y/z
j + (G-1)γ ≤ H
K² - k² ≤ (H+γ-j)/2
0 ≤ γ ≤ Γ = min(e₊, H/(G-1)) < p
0 ≤ j ≤ J = min(inherited cap, H).
```

Set A=α down√(1−u) for the upper endpoint u of δ and s=A/k−1. The inherited cell guard checks A ≥ up√(1−ℓ) ≥ K for the lower endpoint ℓ, and the dual uses s>0. The parity lower bound starts from z²[A²e−(2AK−K²)j+K²g₂]. The product chord on [0,Γ] has slack Gγ(Γ−γ)/2. The tangent to 2AK−K² as a function of K² at k² has slack (A/k)(K−k)². Use jγ≤Jγ to obtain the parity lower bound z²(A²e₋+k²p−Bj+sj²/2+Dγ), where B=2Ak−k²+sH/2 and D=G(p−Γ)/2−k²−sJ/2.

The centered weak-marginal complement d_W/2−d_λ includes αz((e−γ)/2−γ) from the rectangle, at least 3zK²+zj−L_T from the wing, and σ_T from the fixed wing term. With gap=σ_T+z(3k²−2−αe₊)+y, its floor is gap₂+zj+b_γγ, where gap₂=gap+αz(e₊+e₋/2) and b_γ=(3/2)z(G−α). Charge (2/3)pos(gap₂+zj+b_γγ)² and the orthogonal increment (10/3)qzj+(5/6)z²j² with the weak metric coefficient. The same j and γ appear in the parity and marginal terms.

At each supporting point (j₀,γ₀), lower-bound j² by 2j₀j−j₀² and pos(x)² by 2x₀x−x₀² for x₀=pos(gap₂+zj₀+b_γγ₀). The resulting affine lower bound equals a constant plus nonnegative multiples of H−j−(G−1)γ and either e₊−j−γ or j. The verifier checks the decomposition and its nonnegative multipliers in both physical orientations. Both PSD pencils jointly imply PSD of the block matrix with diagonal I+V and off-diagonal X. Its compression to (u,0),(0,Xu), summed over each rectangle or wing basis, yields the selected trace moment inequalities. Use the pinned inverse-frame metric in each orientation, with physical Bob weak or strong, and take the larger response cap. Retain the inherited geometry, trace budget, deficit, feedback and three supporting slope pairs (1,1), (r,r), (r+1/500,r−3/500) with r=L_min/T.

The certificate records each exact demand, response and affine witness, including the inherited cap at the same feedback. For each cell its demand is strictly positive and its square exceeds the larger orientation cap. The least squared gap lies in [1133722,1133723)/10¹² and the least demand minus the outward upper root of the cap lies in [2932157,2932158)/10¹². The certificate is a local exclusion at the fixed half-widths and throughout the stated strip, including purity exactly 49/625.

## Replay

Run from the experiment repository root with Python 3.10 or newer.

```sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-ppt-regional-dual.py > regional-ppt.json
```

The replay loads the sibling calibration source and uses exact fractions with directed roots on the 10⁻¹² grid. The region, including its full affine witnesses and inherited comparisons, is checked against the SHA-256 of the canonical R151 regional certificate object. The output also lists the inherited terminal paths and the closed residual boxes on the target strip. This experiment certifies the stated positive-area exclusion for the registered model, including exact purity.
