module
prelude
public import OmegaInit.Prelude
public import OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion

@[expose] public section

namespace Omega.AxisOrderWitness


open Quaternion.Polynomial

def legI (u v : Int) : Quaternion := ⟨u, v, Int.zero, Int.zero⟩
def legJ (u v : Int) : Quaternion := ⟨v, Int.zero, u, Int.zero⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem integerForward (u v : Int) :
    Eq ((legI u v).mul (legJ u v)) (Quaternion.mk (u.mul v) (v.mul v) (u.mul u) (u.mul v)) :=
  let xs := Values.cons u (.cons v .nil)
  let U := Expr.var Nat.zero
  let V := Expr.var Nat.one
  let P : Coordinates := ⟨U, V, .zero, .zero⟩
  let Q : Coordinates := ⟨V, .zero, U, .zero⟩
  let E := P.mul Q
  Quaternion.ext (E.w.sound (U.mul V) xs rfl) (E.x.sound V.sq xs rfl)
    (E.y.sound U.sq xs rfl) (E.z.sound (U.mul V) xs rfl)

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem integerBackward (u v : Int) :
    Eq ((legJ u v).mul (legI u v)) (Quaternion.mk (u.mul v) (v.mul v) (u.mul u) (u.mul v).neg) :=
  let xs := Values.cons u (.cons v .nil)
  let U := Expr.var Nat.zero
  let V := Expr.var Nat.one
  let P : Coordinates := ⟨U, V, .zero, .zero⟩
  let Q : Coordinates := ⟨V, .zero, U, .zero⟩
  let E := Q.mul P
  Quaternion.ext (E.w.sound (U.mul V) xs rfl) (E.x.sound V.sq xs rfl)
    (E.y.sound U.sq xs rfl) (E.z.sound (U.mul V).neg xs rfl)

#print axioms integerForward
#print axioms integerBackward

def two : Int := Int.ofNat Nat.one.succ
def four : Int := Int.ofNat Nat.one.succ.succ.succ
def first : Quaternion := ⟨two, Int.one, Int.zero, Int.zero⟩
def second : Quaternion := ⟨Int.one, Int.zero, two, Int.zero⟩

theorem positive : Eq (first.mul second) (Quaternion.mk two Int.one four two) := rfl
theorem negative : Eq (second.mul first) (Quaternion.mk two Int.one four two.neg) :=
  Quaternion.ext rfl rfl rfl
    ((congrArg (fun t : Int => t.add Int.zero) (Int.zero_sub two)).trans (Int.add_zero two.neg))
theorem sameClock : Eq (first.mul second).w (second.mul first).w := rfl
theorem equalNorms : Eq (first.mul second).normSq (second.mul first).normSq :=
  (congrArg Quaternion.normSq positive).trans (congrArg Quaternion.normSq negative).symm
theorem separates : Not (Eq (first.mul second).z (second.mul first).z) :=
  fun h => Int.noConfusion (((congrArg Quaternion.z positive).symm.trans h).trans (congrArg Quaternion.z negative))

#print axioms positive
#print axioms negative
#print axioms sameClock
#print axioms equalNorms
#print axioms separates
end Omega.AxisOrderWitness
