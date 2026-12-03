prelude
import OmegaMath.Matrix.LagrangeSchur.ComplexGram

namespace Ch39TopHiggsComplexGram

open Omega Omega.LagrangeSchur
open Omega.LagrangeSchur.ComplexGram
open Omega.Polynomial

noncomputable section

/-- Concatenate the coordinates written in two orthogonal sector bases. -/
def join {A : Type} (light heavy : Sequence A) : Sequence A :=
  Sequence.rec heavy (fun head _ tail => .consFn head tail) light

variable {A : Type} {rel : A → A → Prop}
variable (r : CommRingOps A rel) (law : r.Laws)
include law

private theorem sum_join {B : Type} (f : B → A) (left right : Sequence B) :
    r.eqv ((join left right).sum r.zero r.add f)
      (r.add (left.sum r.zero r.add f) (right.sum r.zero r.add f)) :=
  Sequence.rec (motive := fun left =>
    r.eqv ((join left right).sum r.zero r.add f)
      (r.add (left.sum r.zero r.add f) (right.sum r.zero r.add f)))
    (law.symm (law.zero_add _))
    (fun head tail ih =>
      law.trans (law.add_congr (law.refl (f (head .false))) ih)
        (law.symm (law.add_assoc (f (head .false)) (tail.sum r.zero r.add f)
          (right.sum r.zero r.add f)))) left

/-- Sum the squared minors with one index from each sector. -/
def crossSquares (left right : Sequence (ComplexPair r)) : A :=
  left.sum r.zero r.add (fun p => right.sum r.zero r.add (minorNormSq r p))

private theorem minors_join (left right : Sequence (ComplexPair r)) :
    r.eqv (minorSquares r (join left right))
      (r.add (minorSquares r left) (r.add (crossSquares r left right) (minorSquares r right))) :=
  Sequence.rec (motive := fun left =>
    r.eqv (minorSquares r (join left right))
      (r.add (minorSquares r left) (r.add (crossSquares r left right) (minorSquares r right))))
    (law.symm (law.trans (law.zero_add _) (law.zero_add _)))
    (fun head tail ih =>
      let f := minorNormSq r (head .false)
      let a := tail.sum r.zero r.add f
      let b := right.sum r.zero r.add f
      let c := minorSquares r tail
      let d := crossSquares r tail right
      let e := minorSquares r right
      law.trans (law.add_congr (sum_join r law f tail right) ih)
        (law.trans
          (law.add_congr (law.refl (r.add a b)) (law.symm (law.add_assoc c d e)))
          (law.trans (law.symm (law.add_assoc (r.add a b) (r.add c d) e))
            (law.trans (law.add_congr (law.add_add_add_comm a b c d) (law.refl e))
              (law.add_assoc (r.add a c) (r.add b d) e))))) left

/-- An exact split into the two within-sector Gram slacks and the cross-sector minors. -/
theorem block_gram_split (light heavy : Sequence (ComplexPair r)) :
    r.eqv (gramDet r (join light heavy))
      (r.add (gramDet r light) (r.add (crossSquares r light heavy) (gramDet r heavy))) :=
  law.trans (lagrange_gram r law (join light heavy))
    (law.trans (minors_join r law light heavy)
      (law.add_congr (law.symm (lagrange_gram r law light))
        (law.add_congr (law.refl _) (law.symm (lagrange_gram r law heavy)))))

private theorem sub_add (b a c : A) :
    r.eqv (r.sub b (r.add a c)) (r.sub (r.sub b a) c) :=
  let vars := Variables.cons b (.cons a (.cons c (Variables.nil r)))
  prove r law vars (.sub e0 (.add e1 e2)) (.sub (.sub e0 e1) e2) rfl

private theorem sub_middle (a c b : A) :
    r.eqv (r.sub (r.add a (r.add c b)) c) (r.add a b) :=
  let vars := Variables.cons a (.cons c (.cons b (Variables.nil r)))
  prove r law vars (.sub (.add e0 (.add e1 e2)) e1) (.add e0 e2) rfl

omit law
abbrev R := rationalRing
abbrev Pair := ComplexPair R

def overlapSq (xs : Sequence Pair) : FiniteRatio :=
  R.add (R.square (sumRe R xs)) (R.square (sumIm R xs))

def energyProduct (xs : Sequence Pair) : FiniteRatio :=
  R.mul (sumU2 R xs) (sumV2 R xs)

private theorem minors_nonnegative (xs : Sequence Pair) : RatioNonneg (minorSquares R xs) :=
  Sequence.sum_pairs_closed R RatioNonneg (Int.NonNeg.mk Nat.zero) ratio_nonneg_add
    (minorNormSq R) (fun p q =>
      ratio_nonneg_add _ _ (ratio_nonneg_square (minorRe R p q))
        (ratio_nonneg_square (minorIm R p q))) xs

/-- Cauchy–Schwarz with all cross-sector minors retained on the overlap side. -/
theorem block_cauchy_schwarz (light heavy : Sequence Pair) :
    (R.add (overlapSq (join light heavy)) (crossSquares R light heavy)).Le
      (energyProduct (join light heavy)) :=
  let a := overlapSq (join light heavy)
  let b := energyProduct (join light heavy)
  let c := crossSquares R light heavy
  let L := rationalRingLaws
  ratio_le_of_gap (R.add a c) b (R.add (minorSquares R light) (minorSquares R heavy))
    (L.trans (sub_add R L b a c)
      (L.trans (L.sub_congr
        (L.trans (lagrange_gram R L (join light heavy)) (minors_join R L light heavy))
        (L.refl c))
        (sub_middle R L (minorSquares R light) c (minorSquares R heavy))))
    (ratio_nonneg_add _ _ (minors_nonnegative light) (minors_nonnegative heavy))

set_option maxRecDepth 4096
private def z (re im : Int) : ComplexScalar R :=
  QuadPoly.pair (FiniteRatio.ofInt re) (FiniteRatio.ofInt im)

private def p (a b c d : Int) : Pair := CoordinatePair.of (z a b) (z c d)

private def copies (n : Nat) (entry : Pair) : Sequence Pair :=
  Nat.rec .nil (fun _ tail => .cons entry tail) n

private def halfPhase (sign : Int) : Pair :=
  CoordinatePair.of (QuadPoly.pair ⟨1, 1⟩ R.zero) (QuadPoly.pair R.zero ⟨sign, 1⟩)

private def unitPhase := halfPhase 1
private def oppositePhase := halfPhase (-1)
private def phaseTail := copies 18 unitPhase

/-- Same modulus at every site, common phase across the two blocks. -/
theorem phase_sharp_19 :
    (sumRe R (join (.cons unitPhase .nil) phaseTail)).Equivalent (FiniteRatio.ofInt 0) ∧
    (sumIm R (join (.cons unitPhase .nil) phaseTail)).Equivalent (⟨19, 3⟩ : FiniteRatio) ∧
    (gramDet R (join (.cons unitPhase .nil) phaseTail)).Equivalent (FiniteRatio.ofInt 0) ∧
    (crossSquares R (.cons unitPhase .nil) phaseTail).Equivalent (FiniteRatio.ofInt 0) :=
  ⟨rfl, rfl, rfl, rfl⟩

/-- Flip the relative phase in one block. The 18 cross minors account for all slack. -/
theorem phase_slack_19 :
    (sumRe R (join (.cons oppositePhase .nil) phaseTail)).Equivalent (FiniteRatio.ofInt 0) ∧
    (sumIm R (join (.cons oppositePhase .nil) phaseTail)).Equivalent (⟨17, 3⟩ : FiniteRatio) ∧
    (gramDet R (join (.cons oppositePhase .nil) phaseTail)).Equivalent (⟨9, 1⟩ : FiniteRatio) ∧
    (crossSquares R (.cons oppositePhase .nil) phaseTail).Equivalent (⟨9, 1⟩ : FiniteRatio) :=
  ⟨rfl, rfl, rfl, rfl⟩

-- The chosen shell site comes first, followed by the other sites in published order.
-- Left vector coordinates are scaled by 1000 and rounded as documented in the replay.
private def shellSite := p 862 0 1 0
private def shellTail : Sequence Pair :=
  .cons (p (-93) 1 0 0) (.cons (p (-94) (-2) 0 0)
  (.cons (p 364 (-10) 0 0) (.cons (p (-93) 5 0 0)
  (.cons (p (-94) 2 0 0) (.cons (p (-20) 42 0 0)
  (.cons (p 133 (-39) 0 0) (.cons (p (-10) 48 0 0)
  (.cons (p 105 16 0 0) (.cons (p 84 15 0 0)
  (.cons (p 25 13 0 0) (.cons (p 148 11 0 0)
  (.cons (p (-17) 9 0 0) (.cons (p 64 9 0 0)
  (.cons (p 84 2 0 0) (.cons (p (-18) 11 0 0)
  (.cons (p 105 0 0 0) (.cons (p 25 11 0 0) .nil)))))))))))))))))

private theorem shell_energy :
    (energyProduct (join (.cons shellSite .nil) shellTail)).Equivalent
      (FiniteRatio.ofInt 999626) := by rfl

private theorem shell_overlap :
    (overlapSq (join (.cons shellSite .nil) shellTail)).Equivalent
      (FiniteRatio.ofInt 743044) := by rfl

private theorem shell_cross :
    (crossSquares R (.cons shellSite .nil) shellTail).Equivalent
      (FiniteRatio.ofInt 256582) := by rfl

theorem rounded_shell_site_19 :
    (energyProduct (join (.cons shellSite .nil) shellTail)).Equivalent
      (FiniteRatio.ofInt 999626) ∧
    (overlapSq (join (.cons shellSite .nil) shellTail)).Equivalent
      (FiniteRatio.ofInt 743044) ∧
    (crossSquares R (.cons shellSite .nil) shellTail).Equivalent
      (FiniteRatio.ofInt 256582) :=
  ⟨shell_energy, shell_overlap, shell_cross⟩

#print axioms Omega.LagrangeSchur.ComplexGram.lagrange_gram
#print axioms Omega.LagrangeSchur.ComplexGram.rational_cauchy_schwarz
#print axioms block_gram_split
#print axioms block_cauchy_schwarz
#print axioms phase_sharp_19
#print axioms phase_slack_19
#print axioms rounded_shell_site_19

end

end Ch39TopHiggsComplexGram
