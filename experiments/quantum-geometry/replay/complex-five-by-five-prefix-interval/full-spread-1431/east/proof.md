# Trial 14.31 on the central and eastern spread interval

Under the same unit complex product cap and cap-preserving top-five truncation as the portable 14.32 candidate, fix its least-spread pencil. At trial (1431/100) write (A=69/500), (s(y)=1-A-y), (R_0=s(y)-u), and (B(y)=25((4A)^2-y^2)/24). The new closed comparison covers ([1003/2500,462057/1000000]), with excess (>1/100000) over (B(y)) on each terminal comparison. The R355 high-spread certificate starts at the common endpoint and ends at (69/125). The part of the requested interval still open is ([17/50,1003/2500)).

## Marked cost and exact comparisons

Let (u) be the crossing mark on a panel ([ell,b]), with the two Chern count reserves positive. Keep the R354 notation (R=R_0(y)+z), (W=R-f), (delta=2-r_1-r_2), (Deltage0) for combined side spread, and (R_{max}=B(ell)/P). Take (v>sqrt{B(ell)/6}) by directed rounding and
[
k=rac1{9(3+2v)},qquad P=(2+k)u,qquad J=2+k(1+2u),qquad G=5ku.
]
The R354 spectral packing and principal-minor estimates, with the top-pair, Young and side-spread debits checked panel by panel, imply
[
 P R+J f(R-f)+G Wleft(1+rac{s(y)-f}{2max(u,R)}ight)
 + C_deltadelta-E_Y f
  le B(y) - 	ext{witness charge}.
]
Here (X=R_{max}+1/20), (chi=X/(u+X)), (r=R_0(b)), (C_delta=2(1-X)-3/4-Gs(ell)/(2r)>0), and (E_Y=G^2chi^2/(3/4)). In the first-order estimate the (delta) loss in the denominator is at most (Gs(ell)delta/(2r)), the side debit is (GDelta/(5ell)<5Delta/6), and Young bounds (2Gchisqrt{fdelta}) by (3delta/4+E_Y f).

The Haar budget holds for both R355 finite side rules with independent fifth-root phases at squared latitude (1/6). The symmetric rule has perpendicular squared-coordinate atoms at the four axes with weight (1/20) each and the flat point with weight (4/5). Its pure degree-four term gives (c_4=(2125/64)k) on all four minors. The asymmetric rule from R355 gives (c_2=(555/16)k) on the two chosen witnesses. Its witness squared-coordinate fourth moment is (111/2000). The two rules yield independent comparisons with the same marked and first-order cost.

For erased squared norm at least (ho), the directed two-harmonic calculation gives deficit (>D) on each witness, where (D=lfloor 10^5(0.501+0.117ho)hofloor/10^5-0.00030). The terminal replay uses each cell's downward floor (ho=lfloor10^4min(u,R_0(b)+z_l-f_h)floor/10^4). The four-direction trace allocation and two-direction compression bound of R355 give respective additions
[
 c_4(1-D)[-4A+y-z+2D]_+,qquad
 c_2(1-D)left[-2A+	frac12(y-z)+2D-sqrt{	frac54 z(2y-z)}ight]_+ .
]
The replay considers the two charges separately.

The R354 branch secants and coarse (f), top-pair and slack guards cover the marked crossing. On each closed (z,f) cell a second affine lower bound retains the first-order denominator on that cell. Set (R_l=R_0(b)+z_l), (R_h=min(R_{max},R_0(ell)+z_h)), and (h=1+(s(b)-f_h)/(2max(u,R_h))). A valid lower bound on the marked and first-order part at (z_l) is
[
 P R_l+Jmin{f_l(R_l-f_l),f_h(R_l-f_h)}
 +G h(R_l-f_h)+C_delta[2f_l-R_0(ell)-z_h]_+-E_Y f_h.
]
For (zge z_l) it gains at least ((P+J f_l+G h)(z-z_l)). This follows from (Rge R_l+z-z_l), concavity in (f) of (f(R_l-f)), (s(y)-fge s(b)-f_h>0), and (deltage[2f-R]_+) from (r_3ge f). Choose this bound if it is larger at (z_l) than the original affine secant. The rule deducts (B(ell)) and the target margin for this new bound. The witness check clips to the part where the chosen affine lower bound is insufficient and verifies the perpendicular gap before using Chern witnesses. The four-direction affine test checks both endpoints and the pair checks the sign before squaring. The phase loop permits ratios through 60 with the same directed guards. The largest used ratio is 33.

The rational replay closes 73 panels with 648 terminal comparisons and 35 empty spectral branches. It checks 198 erased floors in 12,486 determinant tiles. Minimum downward affine and signed squared reserves after the target margin are (11714879/10^{12}) and (724088/10^{12}). The maximum directed determinant ceiling is (-393409/10^{12}). The replay excludes the quadratic cofactor charge entirely. An omitted-panel control is rejected and the first panel is unresolved with both witness charges disabled. The R355 high-spread replay reproduces its receipt byte for byte.

## A family with increased weights

For (4leetale5), put (t=1/(eta+1)). Assign mass (p=(eta-2)/(15eta)) to the marked axis, (q=2/[15t(1-t)]) to squared latitude (t), and ((5-eta)/30) to each of the four pure perpendicular axes. At the mixed node choose the flat perpendicular squared coordinates with probability (4/eta) and a uniform coordinate axis otherwise. Use independent fifth-root phases in all five coordinates. All weights are nonnegative and sum to one. The side pair and diagonal squared-coordinate moments at the mixed node are (1/(4eta)) and ((eta-3)/(4eta)). Since (q(1-t)^2=2eta/15) and (qt(1-t)=2/15), the full mixed-coordinate fourth moments equal (1/30) and the same-coordinate fourth moments equal (1/15). Phase orthogonality then gives the same full quartic identity. The original fixed latitude identity supplies (Fle B) pointwise for the reciprocal estimate throughout.

Divide the quartic budget by (25p). Its right side becomes (3eta B/[5(eta-2)]), and the marked minor coefficient is
[
 k_eta=rac{12}{(eta-2)(eta+1)^2(3+2v)}.
]
The first-order weight is (eta k_eta) and the quadratic weight can be (5eta(eta-3)k_eta/2). The latter follows from the lower of the diagonal and mixed ratios for the squared norms of the degree-two monomials. The mixed node's pure fourth-power factor is (eta^3((eta-4)/4+1/64)k_eta). The direct perpendicular axes also pay for the trace brackets. For a witness let (d_i) be its three top deficits, (d=sum d_i), and (b_1,b_2) its two bottom squares of sum (b'). Then (F=2b'(1-d)+2sum_{i<j}d_i d_j+2b_1b_2), so (Fge2(1-D)[T-3+D]_+) by the same deficit and trace inequality used for the fourth minor. On a completion direction (Fge2[T-3]_+), from (Fge0) and the multi-affine cube check (F-2(T-3)=(n-3)(n-4)) on vertices with (n) unit squares. The coefficient on either trace bracket, before (1-D), is therefore
[
 c_eta=eta^3left(	frac14(eta-4)+	frac1{64}ight)k_eta
       +rac{eta(5-eta)}{eta-2}.
]
At (y=17/50, eta=19/4), (c_eta>1.2863), compared with the R355 fixed-latitude pair coefficient of about (1.1463). The larger coefficient comes with the larger normalized budget.

## Scalar obstacle at the requested left endpoint

At (y=17/50), take (a=A, Delta=delta=0, z=3/1000), and for any (uin[6/25,7/25]) let (R=21/40-u), (f=W=R/2). The marked spectrum is ((1,1,u,W,f)). The pointwise reciprocal and perpendicular gap tests hold. At any deficit bound (Dle39/500) the four and pair brackets are at most (-59/1000) and (-1886009963/10^{12}), respectively. All R354 grid deficit floors in this mark range lie below (39/500). A compatible scalar assignment sets the witness traces to (3-39/500) and both completion traces to (5941/2000). Each can have fourth-minor mass and defect zero by taking two squares equal to one, a third square equal to its trace minus two and two zero squares. The centered trace diagonal leaves (373/2000000) of squared Frobenius norm, which fits into an off-diagonal entry and its conjugate in the perpendicular completion block. Thus arbitrary increases of nonnegative weights on these trace brackets cannot make a positive contribution at this family of scalar points.

At these marked spectra the exact marked terms are (F_0=2uR+2fW), (e_{4,0}=uR+(1+2u)fW), and the retained first-order floor is (J_{1,mathrm{lb}}=uW(1+(s(y)-f)/(2max(u,R)))). The reverse-triangle quadratic cofactor floor vanishes. For every (etain[4,5]) the normalized budget exceeds (F_0+k_eta(e_{4,0}+eta J_{1,mathrm{lb}})) by more than (3/500), even with (v) rounded down for an upper bound on the cost. The certificate checks this for 40 closed mark intervals by clearing the positive denominator ((eta-2)(eta+1)^2(3+2v)) and checking the four Bernstein coefficients of the resulting cubic in (eta-4). The check uses the directed upper bounds for the three marked terms and includes the requested shortfall.

For (u=123/500), the guarded phase floor is (3593/50000) at (ho=279/2000). The budget shortfall at (eta=5) exceeds (8010503535/10^{12}). With the other retained terms fixed, a first-order improvement alone must add more than (47/1000) to (J_1), or a quadratic charge alone must supply (J_2>9/1000). These are scalar break-even thresholds. A single contraction pencil realizing the scalar data is outside the construction.
