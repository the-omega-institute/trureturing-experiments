module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaLabelledGuard

noncomputable section
@[expose] public section
namespace Omega.HurwitzCamera
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step Enabled)

def two := Nat.one.succ
def three := two.succ
def four := three.succ
def five := four.succ
def six := five.succ
def ten := five.add five
def twentyFive := five.mul five
def fifty := twentyFive.add twentyFive
def pos := Int.ofNat
def neg (n : Nat) := (Int.ofNat n).neg
def z := Int.zero
def o := Int.one
def x := Quad4.mk (pos fifty) z z z
def y := Quad4.mk (pos twentyFive) (pos twentyFive) (pos twentyFive) (pos twentyFive)
def axis := Quad4.mk z o o o
def undoA := Quad4.mk (pos two) (neg Nat.one) z z
def undoB := Quad4.mk (pos three) z (neg Nat.one) z
def undoDiagonal := Quad4.mk o z (neg Nat.one) z
def xB := Quad4.mk (pos (ten.add five)) z (neg five) z
def yB := Quad4.mk (pos ten) (pos ten) (pos five) (pos five)
def xA := Quad4.mk (pos (ten.add ten)) (neg ten) z z
def yA := Quad4.mk (pos (ten.add five)) (pos five) (pos five) (pos (ten.add five))
def xBA := Quad4.mk (pos six) (neg three) (neg two) (neg Nat.one)
def yBA := Quad4.mk (pos six) (pos two) (pos Nat.one) (pos three)
def xAB := Quad4.mk (pos six) (neg three) (neg two) o
def yAB := Quad4.mk (pos five) (pos three) z (pos four)

set_option maxRecDepth 23000 in
set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem camera_equal :
    And (Eq x.normSq y.normSq) (Eq ((x.mul axis).mul x.conj) ((y.mul axis).mul y.conj)) :=
  And.intro rfl rfl

private theorem blocked_of_score_succ (v : Quad4) (k : Nat)
    (h : Eq (LabelledGuard.score v undoDiagonal two) k.succ) :
    Not (Enabled v undoDiagonal two) :=
  fun ok => Nat.succ_ne_zero k (h.symm.trans
    ((LabelledGuard.enabled_iff_score_zero v undoDiagonal two
      (Nat.succ_le_succ (Nat.zero_le _))).mp ok))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem orderBA :
    And (Step x undoB ten xB) (And (Step xB undoA five xBA)
      (And (Step y undoB ten yB) (And (Step yB undoA five yBA)
      (And (Step xBA undoDiagonal two (Quad4.mk (pos two) (neg two) (neg four) o))
           (Not (Enabled yBA undoDiagonal two)))))) :=
  And.intro (And.intro (Nat.succ_ne_zero _) rfl) (And.intro (And.intro (Nat.succ_ne_zero _) rfl)
    (And.intro (And.intro (Nat.succ_ne_zero _) rfl) (And.intro (And.intro (Nat.succ_ne_zero _) rfl)
    (And.intro (And.intro (Nat.succ_ne_zero _) rfl) (blocked_of_score_succ yBA three rfl)))))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem orderAB :
    And (Step x undoA five xA) (And (Step xA undoB ten xAB)
      (And (Step y undoA five yA) (And (Step yA undoB ten yAB)
      (And (Step xAB undoDiagonal two (Quad4.mk (pos two) (neg Nat.one) (neg four) (pos two)))
           (Not (Enabled yAB undoDiagonal two)))))) :=
  And.intro (And.intro (Nat.succ_ne_zero _) rfl) (And.intro (And.intro (Nat.succ_ne_zero _) rfl)
    (And.intro (And.intro (Nat.succ_ne_zero _) rfl) (And.intro (And.intro (Nat.succ_ne_zero _) rfl)
    (And.intro (And.intro (Nat.succ_ne_zero _) rfl) (blocked_of_score_succ yAB three rfl)))))

end Omega.HurwitzCamera
