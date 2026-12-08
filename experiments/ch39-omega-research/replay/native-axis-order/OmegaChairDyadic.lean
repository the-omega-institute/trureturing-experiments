module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Algebra.Quaternion.Polynomial

noncomputable section
@[expose] public section
namespace Omega.ChairDyadic
open Omega.Quaternion.Polynomial
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- Difference of two consecutive mass windows, the second with coefficient two. -/
def contrast (a b c : Int) : Int := (a.sub b).sub ((b.sub c).add (b.sub c))

def nextWeight (w : Int) : Int := (w.add w).add Int.one

def weight (n : Nat) : Int := Nat.rec Int.one (fun _ => nextWeight) n

def boundary (w a b c : Int) : Int := (a.sub (w.mul b)).add ((w.sub Int.one).mul c)

def sum (t : Nat → Int) (n : Nat) : Int :=
  Nat.rec Int.zero (fun j acc =>
    acc.add ((weight j).mul (contrast (t j) (t j.succ) (t j.succ.succ)))) n

private theorem start (a b : Int) : Eq Int.zero (boundary Int.one a a b) :=
  let v := Values.cons a (.cons b .nil)
  let x := Coordinates.variables Nat.zero
  Expr.zero.sound ((x.w.sub (Expr.one.mul x.w)).add ((Expr.one.sub Expr.one).mul x.x)) v rfl

private theorem advance (w a b c d : Int) :
    Eq ((boundary w a b c).add (w.mul (contrast b c d))) (boundary (nextWeight w) a c d) :=
  let v := Values.cons w (.cons a (.cons b (.cons c (.cons d .nil))))
  let x := Coordinates.variables Nat.zero
  let last := Expr.var Nat.zero.succ.succ.succ.succ
  let nw := x.w.double.add Expr.one
  let bc := (x.x.sub (x.w.mul x.y)).add ((x.w.sub Expr.one).mul x.z)
  (bc.add (x.w.mul ((x.y.sub x.z).sub (x.z.sub last).double))).sound
    ((x.x.sub (nw.mul x.z)).add ((nw.sub Expr.one).mul last)) v rfl

/-- Exact positive-coefficient inversion at every finite truncation of the shell sequence. -/
theorem finite_inversion (t : Nat → Int) (n : Nat) :
    Eq (sum t n) (boundary (weight n) (t Nat.zero) (t n) (t n.succ)) :=
  Nat.rec (motive := fun k => Eq (sum t k) (boundary (weight k) (t Nat.zero) (t k) (t k.succ)))
    (start (t Nat.zero) (t Nat.zero.succ))
    (fun j previous =>
      (congrArg (fun z : Int => z.add ((weight j).mul (contrast (t j) (t j.succ) (t j.succ.succ)))) previous).trans
        (advance (weight j) (t Nat.zero) (t j) (t j.succ) (t j.succ.succ))) n

/-- Every sampled reciprocal-height profile has zero contrast after clearing denominators. -/
theorem cancel_background (k : Int) :
    Eq (contrast ((k.add k).add (k.add k)) (k.add k) k) Int.zero :=
  let v := Values.cons k .nil
  let z := Expr.var Nat.zero
  ((z.double.double.sub z.double).sub (z.double.sub z).double).sound Expr.zero v rfl

end Omega.ChairDyadic
