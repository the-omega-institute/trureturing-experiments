module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaLabelledGuard

noncomputable section
@[expose] public section
namespace Omega.HurwitzPriority
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step Enabled)
def two := Nat.one.succ
def three := two.succ
def five := three.succ.succ
def d2 := five.mul five
def d2twice := d2.add d2
def z := Int.zero
def a := Int.ofNat d2
def b := Int.ofNat d2twice
def ray (v : Int) := Quad4.mk v z z z
def plus (v : Int) := Quad4.mk v v v v
def minus (v : Int) := Quad4.mk v v.neg v.neg v.neg
def rot := minus Int.one

def Tick (x y : Quad4) : Prop :=
  Or (Step x Quad4.one two y) (And (Not (Enabled x Quad4.one two)) (Step x rot two y))

def Halt (x : Quad4) : Prop := And (Not (Enabled x Quad4.one two)) (Not (Enabled x rot two))

def HaltsIn : Nat → Quad4 → Prop :=
  Nat.rec (motive := fun _ => Quad4 → Prop) Halt
    (fun _ previous x => Exists (fun y => And (Tick x y) (previous y)))

theorem deterministic {x u v : Quad4} (hu : Tick x u) (hv : Tick x v) : Eq u v :=
  hu.elim (fun p => hv.elim (fun q => p.deterministic q)
    (fun q => False.elim (q.left (Exists.intro u p))))
    (fun p => hv.elim (fun q => False.elim (p.left (Exists.intro v q)))
      (fun q => p.right.deterministic q.right))

private theorem blocked (x c : Quad4) (k : Nat)
    (h : Eq (LabelledGuard.score x c two) k.succ) : Not (Enabled x c two) :=
  fun ok => Nat.succ_ne_zero k (h.symm.trans
    ((LabelledGuard.enabled_iff_score_zero x c two
      (Nat.succ_le_succ (Nat.zero_le _))).mp ok))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem depth_one : HaltsIn Nat.one (ray b) :=
  Exists.intro (ray a) (And.intro (Or.inl (And.intro (Nat.succ_ne_zero _) rfl))
    (And.intro (blocked (ray a) Quad4.one Nat.zero rfl) (blocked (ray a) rot three rfl)))

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem depth_two : HaltsIn two (plus a) :=
  Exists.intro (ray b) (And.intro
    (Or.inr (And.intro (blocked (plus a) Quad4.one three rfl) (And.intro (Nat.succ_ne_zero _) rfl)))
    depth_one)

set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem depth_three : HaltsIn three (minus a) :=
  Exists.intro (plus a.neg) (And.intro
    (Or.inr (And.intro (blocked (minus a) Quad4.one three rfl) (And.intro (Nat.succ_ne_zero _) rfl)))
    (Exists.intro (ray b.neg) (And.intro
      (Or.inr (And.intro (blocked (plus a.neg) Quad4.one three rfl) (And.intro (Nat.succ_ne_zero _) rfl)))
      (Exists.intro (ray a.neg) (And.intro (Or.inl (And.intro (Nat.succ_ne_zero _) rfl))
        (And.intro (blocked (ray a.neg) Quad4.one Nat.zero rfl)
          (blocked (ray a.neg) rot three rfl)))))))

end Omega.HurwitzPriority
