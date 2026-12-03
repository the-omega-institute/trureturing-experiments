module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.ZeroQuadrature
open Omega.HurwitzTransitions
open Omega.Quaternion.Polynomial
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

def sixteen : Nat := eight.add eight
def thirtyTwo : Nat := sixteen.add sixteen
def sixtyFour : Nat := thirtyTwo.add thirtyTwo
def fiveTwelve : Nat := eight.mul sixtyFour
def twentyFour : Nat := sixteen.add eight
def six : Nat := four.add two
def nine : Nat := eight.succ
def fortyEight : Nat := thirtyTwo.add sixteen
def fiftySeven : Nat := (fortyEight.add eight).succ

/-- The chamber quotas of the minimal equal-weight rule exhaust its 512 nodes. -/
theorem mass_partition :
    Eq ((((twentyFour.mul six).add (thirtyTwo.mul nine)).add fortyEight).add thirtyTwo) fiveTwelve := rfl

/-- If nine times the rule size is a multiple of 512, the rule size itself is a multiple. -/
theorem equal_weight_multiple (n m : Int) (h : Eq (n.mul (Int.ofNat nine)) ((Int.ofNat fiveTwelve).mul m)) :
    Eq n ((Int.ofNat fiveTwelve).mul (((Int.ofNat fiftySeven).mul m).sub n)) :=
  let a := Int.ofNat nine
  let b := Int.ofNat fiftySeven
  let c := Int.ofNat fiveTwelve
  let vals := Values.cons n (.cons m (.cons a (.cons b (.cons c .nil))))
  let X := Coordinates.variables Nat.zero
  let N := X.w
  let M := X.x
  let A := X.y
  let B := X.z
  let C := Expr.var Nat.zero.succ.succ.succ.succ
  let ident : Eq ((b.mul a).sub c) Int.one := rfl
  let h1 : Eq n (((b.mul a).sub c).mul n) := (Int.one_mul n).symm.trans (congrArg (fun k : Int => k.mul n) ident.symm)
  let h2 := (((B.mul A).sub C).mul N).sound ((B.mul (N.mul A)).sub (C.mul N)) vals rfl
  let h3 := congrArg (fun k : Int => (b.mul k).sub (c.mul n)) h
  let h4 := ((B.mul (C.mul M)).sub (C.mul N)).sound (C.mul ((B.mul M).sub N)) vals rfl
  h1.trans (h2.trans (h3.trans h4))

end Omega.ZeroQuadrature
