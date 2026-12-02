module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Computability.QuaternionFractran
public import OmegaMath.Algebra.Quaternion.Polynomial
public import OmegaMath.Arithmetic.Euclidean.Division

noncomputable section
@[expose] public section
namespace Omega.LabelledGuard
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step Enabled)
open Quaternion.Polynomial

def flip (q : Quad4) : Quad4 := ⟨q.w,q.x,q.y,q.z.neg⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem reverseRelative (q : Quad4) :
    Eq ((flip q).mul q.conj)
      (Quad4.mk ((q.dot q).sub (q.z.square.add q.z.square))
        ((q.y.add q.y).mul q.z).neg ((q.x.add q.x).mul q.z) ((q.w.add q.w).mul q.z).neg) :=
  let values := Values.cons q.w (.cons q.x (.cons q.y (.cons q.z .nil)))
  let a := Coordinates.variables Nat.zero
  let b : Coordinates := ⟨a.w,a.x,a.y,a.z.neg⟩
  let lhs := b.mul a.conj
  let rhs : Coordinates := ⟨(a.dot a).sub a.z.sq.double, (a.y.double.mul a.z).neg,
    a.x.double.mul a.z, (a.w.double.mul a.z).neg⟩
  Quad4.ext (lhs.w.sound rhs.w values rfl) (lhs.x.sound rhs.x values rfl)
    (lhs.y.sound rhs.y values rfl) (lhs.z.sound rhs.z values rfl)

def residual (a : Int) (d : Nat) : Nat := (Arithmetic.divMod a.natAbs d).remainder

def score (x c : Quad4) (d : Nat) : Nat :=
  let v := x.mul c
  ((residual v.w d).add (residual v.x d)).add ((residual v.y d).add (residual v.z d))

private theorem integralQuotient (v : Int) (d k : Nat) (h : Eq v.natAbs (d.mul k)) :
    Exists (fun q : Int => Eq v ((Int.ofNat d).mul q)) :=
  Int.rec (motive := fun v => Eq v.natAbs (d.mul k) →
    Exists (fun q : Int => Eq v ((Int.ofNat d).mul q)))
    (fun _ eq => Exists.intro (Int.ofNat k) (congrArg Int.ofNat eq))
    (fun _ eq => Exists.intro (Int.negOfNat k)
      ((congrArg Int.negOfNat eq).trans (Int.ofNat_mul_negOfNat d k).symm)) v h

private theorem residual_iff (v : Int) (d : Nat) (hd : Nat.lt Nat.zero d) :
    Iff (Exists (fun q : Int => Eq v ((Int.ofNat d).mul q))) (Eq (residual v d) Nat.zero) :=
  Iff.intro
    (fun h => h.elim (fun q eq => (Arithmetic.dvd_iff_remainder_zero _ _ hd).mp
      (Exists.intro q.natAbs ((congrArg Int.natAbs eq).trans (Int.natAbs_mul _ _)))))
    (fun h => ((Arithmetic.dvd_iff_remainder_zero _ _ hd).mpr h).elim
      (fun k eq => integralQuotient v d k eq))

theorem enabled_iff_score_zero (x c : Quad4) (d : Nat) (hd : Nat.lt Nat.zero d) :
    Iff (Enabled x c d) (Eq (score x c d) Nat.zero) :=
  let v := x.mul c
  Iff.intro
    (fun h => h.elim (fun q step =>
      let z := fun (f : Quad4 → Int) (eq : Eq (f v) ((Int.ofNat d).mul (f q))) =>
        (residual_iff _ _ hd).mp (Exists.intro _ eq)
      Eq.map₂ Nat.add
        (Eq.map₂ Nat.add (z Quad4.w (congrArg Quad4.w step.right)) (z Quad4.x (congrArg Quad4.x step.right)))
        (Eq.map₂ Nat.add (z Quad4.y (congrArg Quad4.y step.right)) (z Quad4.z (congrArg Quad4.z step.right)))))
    (fun h =>
      let halves := Nat.eq_zero_of_add_eq_zero h
      let l := Nat.eq_zero_of_add_eq_zero halves.left
      let r := Nat.eq_zero_of_add_eq_zero halves.right
      ((residual_iff v.w d hd).mpr l.left).elim (fun w hw =>
      ((residual_iff v.x d hd).mpr l.right).elim (fun x hx =>
      ((residual_iff v.y d hd).mpr r.left).elim (fun y hy =>
      ((residual_iff v.z d hd).mpr r.right).elim (fun z hz =>
        Exists.intro (Quad4.mk w x y z) (And.intro
          (fun hd0 => Nat.not_succ_le_zero Nat.zero (hd0 ▸ hd)) (Quad4.ext hw hx hy hz)))))))

def five : Nat := Nat.one.succ.succ.succ.succ
def thirteen : Nat := (five.add five).succ.succ.succ

structure Scores where
  fivePlus : Nat
  fiveMinus : Nat
  thirteenPlus : Nat
  thirteenMinus : Nat

def menu (v : Quad4) : Scores :=
  let c := fun k : Int => Quad4.mk k Int.zero Int.one Int.zero
  let h5 := Int.ofNat Nat.one.succ
  let h13 := Int.ofNat five
  ⟨score v (c h5) five, score v (c h5.neg) five,
    score v (c h13) thirteen, score v (c h13.neg) thirteen⟩

def slopeHalf : Quad4 :=
  ⟨Int.ofNat five.succ, Int.ofNat Nat.one.succ.succ, Int.ofNat Nat.one.succ, Int.ofNat Nat.one⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
set_option maxRecDepth 8192 in
theorem slopeHalfMenu :
    And (Eq (menu slopeHalf) ⟨Nat.zero, five.succ.succ.succ.succ, thirteen.succ, thirteen.succ.succ⟩)
      (Eq (menu (flip slopeHalf)) ⟨Nat.one.succ.succ, five.succ, (five.add five), (five.succ.succ.succ.succ.add (five.add five))⟩) :=
  And.intro rfl rfl

def slopeThird : Quad4 :=
  ⟨Int.ofNat five.succ, Int.ofNat Nat.one.succ, Int.ofNat Nat.one.succ.succ, Int.ofNat Nat.one⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
set_option maxRecDepth 8192 in
theorem slopeThirdMenu :
    And (Eq (menu slopeThird) ⟨thirteen, Nat.zero, ((five.add five).succ.succ.add thirteen), (thirteen.succ.succ.add thirteen.succ.succ)⟩)
      (Eq (menu (flip slopeThird)) ⟨five.succ, five.succ.succ, ((five.add five).succ.add (five.add five).succ.succ), (thirteen.succ.succ.succ.add thirteen.succ.succ.succ)⟩) :=
  And.intro rfl rfl

def slopeTwoThirds : Quad4 :=
  ⟨Int.ofNat thirteen.succ.succ, Int.ofNat (five.add five), Int.ofNat Nat.one.succ.succ, Int.ofNat Nat.one.succ⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
set_option maxRecDepth 8192 in
theorem slopeTwoThirdsMenu :
    And (Eq (menu slopeTwoThirds) ⟨(five.add five), (five.add five), (thirteen.add thirteen.succ), Nat.zero⟩)
      (Eq (menu (flip slopeTwoThirds)) ⟨five.succ, thirteen.succ, (five.add five).succ, thirteen.succ.succ.succ⟩) :=
  And.intro rfl rfl

def slopeFifth : Quad4 :=
  ⟨Int.ofNat thirteen.succ.succ, Int.ofNat Nat.one.succ.succ, Int.ofNat (five.add five), Int.ofNat Nat.one.succ⟩

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
set_option maxRecDepth 8192 in
theorem slopeFifthMenu :
    And (Eq (menu slopeFifth) ⟨five.succ, Nat.one.succ.succ.succ, Nat.zero, (thirteen.add thirteen.succ)⟩)
      (Eq (menu (flip slopeFifth)) ⟨Nat.one.succ.succ.succ, five.succ, (five.add five).succ, thirteen.succ.succ.succ⟩) :=
  And.intro rfl rfl

end Omega.LabelledGuard
