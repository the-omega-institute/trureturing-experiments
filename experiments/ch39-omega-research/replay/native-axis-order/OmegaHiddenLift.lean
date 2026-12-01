module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Computability.QuaternionFractran
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.HiddenLift
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step Enabled)
open Quaternion.Polynomial

private def inputs (q : Quad4) (rest : Values) : Values :=
  .cons q.w (.cons q.x (.cons q.y (.cons q.z rest)))

private def sum (x y : Coordinates) : Coordinates :=
  ⟨x.w.add y.w, x.x.add y.x, x.y.add y.y, x.z.add y.z⟩

private def four := Nat.one.succ.succ.succ

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem numeratorShift (x c u : Quad4) (k : Int) :
    Eq (x.mul (c.add (Quad4.scale k u))) ((x.mul c).add (Quad4.scale k (x.mul u))) :=
  let values := inputs x (inputs c (inputs u (.cons k .nil)))
  let X := Coordinates.variables Nat.zero
  let C := Coordinates.variables four
  let U := Coordinates.variables (four.add four)
  let K := Expr.var ((four.add four).add four)
  let L := X.mul (sum C (U.scale K))
  let R := sum (X.mul C) ((X.mul U).scale K)
  Quad4.ext (L.w.sound R.w values rfl) (L.x.sound R.x values rfl)
    (L.y.sound R.y values rfl) (L.z.sound R.z values rfl)

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem stateShift (x c u : Quad4) (k : Int) :
    Eq ((x.add (Quad4.scale k u)).mul c) ((x.mul c).add (Quad4.scale k (u.mul c))) :=
  let values := inputs x (inputs c (inputs u (.cons k .nil)))
  let X := Coordinates.variables Nat.zero
  let C := Coordinates.variables four
  let U := Coordinates.variables (four.add four)
  let K := Expr.var ((four.add four).add four)
  let L := (sum X (U.scale K)).mul C
  let R := sum (X.mul C) ((U.mul C).scale K)
  Quad4.ext (L.w.sound R.w values rfl) (L.x.sound R.x values rfl)
    (L.y.sound R.y values rfl) (L.z.sound R.z values rfl)

private theorem factor (p k : Int) (q r : Quad4) :
    Eq ((Quad4.scale p q).add (Quad4.scale (p.mul k) r))
      (Quad4.scale p (q.add (Quad4.scale k r))) :=
  let coord := fun a b : Int =>
    (congrArg (p.mul a).add (Int.mul_assoc p k b)).trans (Int.mul_add p a (k.mul b)).symm
  Quad4.ext (coord q.w r.w) (coord q.x r.x) (coord q.y r.y) (coord q.z r.z)

theorem stepNumerator {x c q : Quad4} {d : Nat} (h : Step x c d q) (u : Quad4) (k : Int) :
    Step x (c.add (Quad4.scale ((Int.ofNat d).mul k) u)) d
      (q.add (Quad4.scale k (x.mul u))) :=
  And.intro h.left ((numeratorShift x c u ((Int.ofNat d).mul k)).trans
    ((congrArg (fun a : Quad4 => a.add (Quad4.scale ((Int.ofNat d).mul k) (x.mul u))) h.right).trans
      (factor (Int.ofNat d) k q (x.mul u))))

theorem stepState {x c q : Quad4} {d : Nat} (h : Step x c d q) (u : Quad4) (k : Int) :
    Step (x.add (Quad4.scale ((Int.ofNat d).mul k) u)) c d
      (q.add (Quad4.scale k (u.mul c))) :=
  And.intro h.left ((stateShift x c u ((Int.ofNat d).mul k)).trans
    ((congrArg (fun a : Quad4 => a.add (Quad4.scale ((Int.ofNat d).mul k) (u.mul c))) h.right).trans
      (factor (Int.ofNat d) k q (u.mul c))))

private theorem cancelShift (a u : Quad4) (d k : Int) :
    Eq ((a.add (Quad4.scale (d.mul k) u)).add (Quad4.scale (d.mul k.neg) u)) a :=
  let coord := fun w v : Int =>
    let x := (d.mul k).mul v
    let hn := (congrArg (fun t : Int => t.mul v) (Int.mul_neg d k)).trans (Int.neg_mul (d.mul k) v)
    (congrArg (w.add x).add hn).trans (Int.add_sub_cancel w x)
  Quad4.ext (coord a.w u.w) (coord a.x u.x) (coord a.y u.y) (coord a.z u.z)

theorem enabledNumerator (x c u : Quad4) (d : Nat) (k : Int) :
    Iff (Enabled x c d) (Enabled x (c.add (Quad4.scale ((Int.ofNat d).mul k) u)) d) :=
  Iff.intro
    (fun h => h.elim (fun _ step => Exists.intro _ (stepNumerator step u k)))
    (fun h => h.elim (fun _ step =>
      (cancelShift c u (Int.ofNat d) k) ▸
        (Exists.intro _ (stepNumerator step u k.neg) : Enabled x _ d)))

theorem enabledState (x c u : Quad4) (d : Nat) (k : Int) :
    Iff (Enabled x c d) (Enabled (x.add (Quad4.scale ((Int.ofNat d).mul k) u)) c d) :=
  Iff.intro
    (fun h => h.elim (fun _ step => Exists.intro _ (stepState step u k)))
    (fun h => h.elim (fun _ step =>
      (cancelShift x u (Int.ofNat d) k) ▸
        (Exists.intro _ (stepState step u k.neg) : Enabled _ c d)))

#print axioms enabledNumerator
#print axioms enabledState
#print axioms stepNumerator
#print axioms stepState
end Omega.HiddenLift
