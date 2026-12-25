module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaHurwitzTransitions

noncomputable section
@[expose] public section
namespace Omega.OrbitDenominators
open Omega.Quaternion.Polynomial
open Omega.HurwitzTransitions (intPower)
set_option autoImplicit false
set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat

/-- The oriented four-dimensional orbit normal form with integer scale q. -/
def frameStep (p s q : Int) (v : Quaternion) : Quaternion :=
  ⟨(p.mul v.y).sub (s.mul v.z),q.mul v.w,q.mul v.x,(s.mul v.y).add (p.mul v.z)⟩

private def abstractStep (p s q : Expr) (v : Coordinates) : Coordinates :=
  ⟨(p.mul v.y).sub (s.mul v.z),q.mul v.w,q.mul v.x,(s.mul v.y).add (p.mul v.z)⟩

/-- A four-step identity valid for every integer scaling and every initial vector. -/
theorem frame_recurrence (p s q : Int) (v : Quaternion) :
    let f := frameStep p s q
    let q2 := q.mul q
    let det := ((p.mul p).add (s.mul s)).mul q2
    Eq (f (f (f (f v)))) (((Quaternion.scale p (f (f (f v)))).add
      (Quaternion.scale (p.mul q2) (f v))).sub (Quaternion.scale det v)) :=
  let V := Coordinates.variables Nat.zero
  let K := Coordinates.variables Nat.zero.succ.succ.succ.succ
  let step := abstractStep K.w K.x K.y
  let q2 := K.y.sq
  let det := (K.w.sq.add K.x.sq).mul q2
  let lhs := step (step (step (step V)))
  let left := Coordinates.scale K.w (step (step (step V)))
  let middle := Coordinates.scale (K.w.mul q2) (step V)
  let right := Coordinates.scale det V
  let rhs : Coordinates := ⟨(left.w.add middle.w).sub right.w,(left.x.add middle.x).sub right.x,
    (left.y.add middle.y).sub right.y,(left.z.add middle.z).sub right.z⟩
  let values := Values.cons v.w (.cons v.x (.cons v.y (.cons v.z (.cons p (.cons s (.cons q .nil))))))
  Quaternion.ext (lhs.w.sound rhs.w values rfl) (lhs.x.sound rhs.x values rfl)
    (lhs.y.sound rhs.y values rfl) (lhs.z.sound rhs.z values rfl)

/-- Consecutive numerators of h₃,h₄,h₅,h₆ shifted forwards together. -/
structure Window where
  first : Int
  second : Int
  third : Int
  fourth : Int

def initial (p q : Int) : Window :=
  let q2 := q.mul q
  let p2 := p.mul p
  ⟨p,p2.sub q2,p.mul (p2.sub q2),intPower p Nat.zero.succ.succ.succ.succ⟩

def advance (p q : Int) (w : Window) : Window :=
  let q2 := q.mul q
  ⟨w.second,w.third,w.fourth,((p.mul w.fourth).add ((p.mul q2).mul w.second)).sub ((q2.mul q2).mul w.first)⟩

def numerators (p q : Int) (n : Nat) : Window :=
  Nat.rec (initial p q) (fun _ w => advance p q w) n

def remainder (p q : Int) (n : Nat) : Int :=
  Nat.rec Int.zero (fun k previous =>
    let w := numerators p q k
    ((p.mul previous).add (p.mul w.second)).sub ((q.mul q).mul w.first)) n

private theorem regroup (p z h e a b : Int) :
    Eq (((p.mul (h.add (z.mul e))).add ((p.mul z).mul b)).sub ((z.mul z).mul a))
      ((p.mul h).add (z.mul (((p.mul e).add (p.mul b)).sub (z.mul a)))) :=
  let P := Expr.var Nat.zero
  let Z := Expr.var Nat.zero.succ
  let H := Expr.var Nat.zero.succ.succ
  let E := Expr.var Nat.zero.succ.succ.succ
  let A := Expr.var Nat.zero.succ.succ.succ.succ
  let B := Expr.var Nat.zero.succ.succ.succ.succ.succ
  let values := Values.cons p (.cons z (.cons h (.cons e (.cons a (.cons b .nil)))))
  (((P.mul (H.add (Z.mul E))).add ((P.mul Z).mul B)).sub ((Z.mul Z).mul A)).sound
    ((P.mul H).add (Z.mul (((P.mul E).add (P.mul B)).sub (Z.mul A)))) values rfl

/-- The numerator of h_(n+6) is p^(n+4) modulo q² at every natural n. -/
theorem numerator_remainder (p q : Int) (n : Nat) :
    Eq (numerators p q n).fourth
      ((intPower p n.succ.succ.succ.succ).add ((q.mul q).mul (remainder p q n))) :=
  Nat.rec (motive := fun k => Eq (numerators p q k).fourth
      ((intPower p k.succ.succ.succ.succ).add ((q.mul q).mul (remainder p q k))))
    (let h := intPower p Nat.zero.succ.succ.succ.succ
     let H := Expr.var Nat.zero
     let Z := Expr.var Nat.zero.succ
     H.sound (H.add (Z.mul Expr.zero)) (.cons h (.cons (q.mul q) .nil)) rfl)
    (fun k previous =>
      let w := numerators p q k
      let z := q.mul q
      let enter := congrArg (fun v : Int => ((p.mul v).add ((p.mul z).mul w.second)).sub ((z.mul z).mul w.first)) previous
      enter.trans (regroup p z (intPower p k.succ.succ.succ.succ) (remainder p q k) w.first w.second))
    n

def seven : Int :=
  let two := Int.one.add Int.one
  (two.mul (two.add Int.one)).add Int.one

def rationalLeft : Quaternion := ⟨Int.one,Int.one,seven.neg,seven.neg⟩
def rationalRight : Quaternion := ⟨seven,seven.neg,Int.one,Int.one.neg⟩

/-- Norms, first overlap and scalar-circle condition for the signed overlap 7/25. -/
theorem rational_gate_data :
    let l := rationalLeft
    let r := rationalRight
    let ten := seven.add ((Int.one.add Int.one).add Int.one)
    let norm := ten.mul ten
    let squares := (l.w.mul l.w).add (r.w.mul r.w)
    And (Eq (l.dot l) norm) (And (Eq (r.dot r) norm)
      (And (Eq (l.dot r) Int.zero) (Eq (squares.add squares) norm))) :=
  ⟨rfl,⟨rfl,⟨rfl,rfl⟩⟩⟩

end Omega.OrbitDenominators
