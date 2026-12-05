module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.ChairContact
open Omega.Quaternion.Polynomial
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- An axial coordinate measured from a transported origin is translation invariant. -/
theorem translated_height (point origin shift : Int) :
    Eq ((point.sub shift).sub (origin.sub shift)) (point.sub origin) :=
  let vals := Values.cons point (.cons origin (.cons shift .nil))
  let p := Expr.var Nat.zero
  let o := Expr.var Nat.zero.succ
  let s := Expr.var Nat.zero.succ.succ
  ((p.sub s).sub (o.sub s)).sound (p.sub o) vals rfl

/-- An orientation-reversing axial chart transports its normal as well as its origin. -/
theorem reversed_height (point origin shift : Int) :
    Eq (((point.sub shift).neg.sub (origin.sub shift).neg).neg) (point.sub origin) :=
  let vals := Values.cons point (.cons origin (.cons shift .nil))
  let p := Expr.var Nat.zero
  let o := Expr.var Nat.zero.succ
  let s := Expr.var Nat.zero.succ.succ
  (((p.sub s).neg.sub (o.sub s).neg).neg).sound (p.sub o) vals rfl

/-- The sine numerator for (1,1,n),(1,1,m) factors as twice the squared shell gap. -/
theorem shell_gram (n m : Int) :
    Eq ((((Int.one.add Int.one).add (n.mul n)).mul ((Int.one.add Int.one).add (m.mul m))).sub
      (((Int.one.add Int.one).add (n.mul m)).mul ((Int.one.add Int.one).add (n.mul m))))
      ((Int.one.add Int.one).mul ((m.sub n).mul (m.sub n))) :=
  let vals := Values.cons n (.cons m .nil)
  let a := Expr.var Nat.zero
  let b := Expr.var Nat.zero.succ
  let two := Expr.one.add Expr.one
  let d := two.add (a.mul b)
  (((two.add a.sq).mul (two.add b.sq)).sub d.sq).sound (two.mul (b.sub a).sq) vals rfl

end Omega.ChairContact
