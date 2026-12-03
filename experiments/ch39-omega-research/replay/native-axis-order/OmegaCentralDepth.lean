module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaCentralBlock
public import OmegaMath.Algebra.Quaternion.Polynomial

/-! Integer matrix and row sum after any number of pairs of ordered central splits. -/
noncomputable section
@[expose] public section

namespace Omega.OctantCentralDepth

open OctantCentralBlock Quaternion.Polynomial

set_option allowUnsafeReducibility true
attribute [local semireducible] Nat.add Nat.mul Int.subNatNat

def block (b : Int) : Mat3 := symmetricBlock (b.add Int.one) b
def four : Int := Int.two.add Int.two
def next (b : Int) : Int := (four.mul b).add Int.one
def rowSum (b : Int) : Int := (b.add Int.one).add (b.add b)

private theorem multiply_pair (b : Int) : Eq ((center.mul center).mul (block b)) (block (next b)) :=
  let z := Expr.var Nat.zero
  let v := Values.cons b .nil
  let t := Expr.one.double
  let u := z.add .one
  let target := (t.double.mul z).add .one
  let dot := fun (a b c x y z : Expr) => (a.mul x).add ((b.mul y).add (c.mul z))
  Mat3.ext
    (Vec3.ext ((dot t .one .one u z z).sound (target.add .one) v rfl)
      ((dot t .one .one z u z).sound target v rfl) ((dot t .one .one z z u).sound target v rfl))
    (Vec3.ext ((dot .one t .one u z z).sound target v rfl)
      ((dot .one t .one z u z).sound (target.add .one) v rfl)
      ((dot .one t .one z z u).sound target v rfl))
    (Vec3.ext ((dot .one .one t u z z).sound target v rfl)
      ((dot .one .one t z u z).sound target v rfl)
      ((dot .one .one t z z u).sound (target.add .one) v rfl))

private theorem update_sum (b : Int) : Eq (rowSum (next b)) (four.mul (rowSum b)) :=
  let z := Expr.var Nat.zero
  let f := Expr.one.double.double
  let t := (f.mul z).add .one
  let row := fun (a : Expr) => (a.add .one).add (a.add a)
  (row t).sound (f.mul (row z)) (.cons b .nil) rfl

def coefficient (k : Nat) : Int := Nat.rec Int.zero (fun _ b => next b) k
def pairs (k : Nat) : Mat3 := Nat.rec Mat3.one (fun _ a => (center.mul center).mul a) k
def fourPower (k : Nat) : Int := Nat.rec Int.one (fun _ s => four.mul s) k

theorem central_matrix (k : Nat) : Eq (pairs k) (block (coefficient k)) :=
  Nat.rec (motive := fun j => Eq (pairs j) (block (coefficient j))) rfl
    (fun j ih => (congrArg (center.mul center).mul ih).trans (multiply_pair (coefficient j))) k

theorem central_row_sum (k : Nat) : Eq (rowSum (coefficient k)) (fourPower k) :=
  Nat.rec (motive := fun j => Eq (rowSum (coefficient j)) (fourPower j)) rfl
    (fun j ih => (update_sum (coefficient j)).trans (congrArg four.mul ih)) k

end Omega.OctantCentralDepth
