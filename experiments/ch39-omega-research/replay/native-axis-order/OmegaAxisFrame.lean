module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaAxisOrderWitness

noncomputable section
@[expose] public section
namespace Omega.AxisFrame
open AxisOrderWitness Quaternion.Polynomial

def rotate (q : Quaternion) : Quaternion := ⟨q.z, q.x, q.y, q.w.neg⟩
def mirror (q : Quaternion) : Quaternion := ⟨q.w, q.x, q.y, q.z.neg⟩
def halfTurn : Quaternion := ⟨Int.one, Int.zero, Int.zero, Int.one.neg⟩
def axial : Quaternion := ⟨Int.zero, Int.zero, Int.zero, Int.one⟩

theorem orderMatch (u v : Int) :
    Eq (rotate ((legI u v).mul (legJ u v))) ((legJ u v).mul (legI u v)) :=
  (congrArg rotate (integerForward u v)).trans (integerBackward u v).symm

private def inputs (q : Quaternion) (rest : Values) : Values :=
  .cons q.w (.cons q.x (.cons q.y (.cons q.z rest)))

private def fourIndex : Nat := Nat.one.succ.succ.succ

private def turnExpr (q : Coordinates) : Coordinates := ⟨q.z, q.x, q.y, q.w.neg⟩
private def mirrorExpr (q : Coordinates) : Coordinates := ⟨q.w, q.x, q.y, q.z.neg⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem rawBilateral (q : Quaternion) :
    Eq ((halfTurn.mul q).mul halfTurn) (Quaternion.scale two (rotate q)) :=
  let xs := inputs q .nil
  let Q := Coordinates.variables Nat.zero
  let H : Coordinates := ⟨.one, .zero, .zero, Expr.one.neg⟩
  let L := (H.mul Q).mul H
  let R := (turnExpr Q).scale (Expr.one.add .one)
  Quaternion.ext (L.w.sound R.w xs rfl) (L.x.sound R.x xs rfl)
    (L.y.sound R.y xs rfl) (L.z.sound R.z xs rfl)

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem rotateTwice (q : Quaternion) :
    Eq (rotate (rotate q)) ((axial.mul q).mul axial) :=
  let xs := inputs q .nil
  let Q := Coordinates.variables Nat.zero
  let K : Coordinates := ⟨.zero, .zero, .zero, .one⟩
  let L := turnExpr (turnExpr Q)
  let R := (K.mul Q).mul K
  Quaternion.ext (L.w.sound R.w xs rfl) (L.x.sound R.x xs rfl)
    (L.y.sound R.y xs rfl) (L.z.sound R.z xs rfl)

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem dotInvariant (p q : Quaternion) :
    Eq ((rotate p).dot (rotate q)) (p.dot q) :=
  let xs := inputs p (inputs q .nil)
  let P := Coordinates.variables Nat.zero
  let Q := Coordinates.variables fourIndex
  ((turnExpr P).dot (turnExpr Q)).sound (P.dot Q) xs rfl

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem mirrorReverses (p q : Quaternion) :
    Eq (mirror (p.mul q)) ((mirror q).mul (mirror p)) :=
  let xs := inputs p (inputs q .nil)
  let P := Coordinates.variables Nat.zero
  let Q := Coordinates.variables fourIndex
  let L := mirrorExpr (P.mul Q)
  let R := (mirrorExpr Q).mul (mirrorExpr P)
  Quaternion.ext (L.w.sound R.w xs rfl) (L.x.sound R.x xs rfl)
    (L.y.sound R.y xs rfl) (L.z.sound R.z xs rfl)

#print axioms orderMatch
#print axioms rawBilateral
#print axioms rotateTwice
#print axioms dotInvariant
#print axioms mirrorReverses
end Omega.AxisFrame
