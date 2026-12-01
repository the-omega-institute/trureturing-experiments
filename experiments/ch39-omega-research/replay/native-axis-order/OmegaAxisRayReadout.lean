module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaAxisOrderWitness
public import OmegaMath.Ternion.Heap.Fidelity

noncomputable section
@[expose] public section
namespace Omega.AxisRayReadout
open AxisOrderWitness Quaternion.Polynomial

def reference : Quaternion := ⟨Int.one, Int.one, Int.one, Int.one⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem forwardDot (u v : Int) :
    Eq (reference.dot ((legI u v).mul (legJ u v))) ((u.add v).mul (u.add v)) :=
  let Vals := Values.cons u (.cons v .nil)
  let U := Expr.var Nat.zero
  let V := Expr.var Nat.one
  let P : Coordinates := ⟨U, V, .zero, .zero⟩
  let Q : Coordinates := ⟨V, .zero, U, .zero⟩
  let A : Coordinates := ⟨.one, .one, .one, .one⟩
  (A.dot (P.mul Q)).sound (U.add V).sq Vals rfl

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem backwardDot (u v : Int) :
    Eq (reference.dot ((legJ u v).mul (legI u v))) ((u.mul u).add (v.mul v)) :=
  let Vals := Values.cons u (.cons v .nil)
  let U := Expr.var Nat.zero
  let V := Expr.var Nat.one
  let P : Coordinates := ⟨U, V, .zero, .zero⟩
  let Q : Coordinates := ⟨V, .zero, U, .zero⟩
  let A : Coordinates := ⟨.one, .one, .one, .one⟩
  (A.dot (Q.mul P)).sound (U.sq.add V.sq) Vals rfl

def five : Nat := Nat.one.succ.succ.succ.succ
def oneHundred : Nat := (five.mul five).mul Nat.one.succ.succ.succ
def nine : Int := Int.ofNat ((Nat.one.succ.succ).mul Nat.one.succ.succ)
def eightyOne : Int := nine.mul nine

theorem forwardReference : Eq (Ternion.kappa reference (first.mul second))
    (IntRatio.value eightyOne oneHundred) :=
  Eq.map₂ IntRatio.value (congrArg Int.square (forwardDot two Int.one)) rfl

theorem backwardReference : Eq (Ternion.kappa reference (second.mul first))
    (IntRatio.value (Int.ofNat (five.mul five)) oneHundred) :=
  Eq.map₂ IntRatio.value (congrArg Int.square (backwardDot two Int.one))
    (congrArg reference.normSq.mul equalNorms.symm)

#print axioms forwardDot
#print axioms backwardDot
#print axioms forwardReference
#print axioms backwardReference
end Omega.AxisRayReadout
