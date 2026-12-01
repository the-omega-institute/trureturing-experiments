module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaLabelledGuard

noncomputable section
@[expose] public section
namespace Omega.RationalArcCamera
open Geometry.BargmannGram (Quad4)
open Computability.QuaternionFractran (Step Enabled)

def two := Nat.one.succ
def three := two.succ
def four := three.succ
def five := four.succ
def seven := five.succ.succ
def eight := seven.succ
def thirteen := (seven.add five).succ
def sixtyFive := thirteen.mul five
def pos := Int.ofNat
def z := Int.zero
def one := Int.one
def a := Quad4.mk (pos seven) (pos four) z z
def b := Quad4.mk (pos three) z (pos two) z
def c := Quad4.mk (pos eight) one z z
def d := Quad4.mk (pos two) z (pos three) z
def axis := Quad4.mk z one z z
def k := Quad4.mk z z z one
def first := b.mul a
def other := k.mul (d.mul c)

set_option maxRecDepth 24000 in
set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem equalCamera :
    And (Eq first.normSq other.normSq)
      (Eq ((first.mul axis).mul first.conj) ((other.mul axis).mul other.conj)) :=
  And.intro rfl rfl

set_option maxRecDepth 24000 in
set_option allowUnsafeReducibility true in
attribute [local semireducible] Omega.Nat.add Omega.Nat.mul Omega.Int.subNatNat in
theorem oneStep :
    And (Step first a.conj sixtyFive b) (Not (Enabled other a.conj sixtyFive)) :=
  And.intro (And.intro (Nat.succ_ne_zero _) rfl)
    (fun ok => Nat.succ_ne_zero _ ((LabelledGuard.enabled_iff_score_zero other a.conj sixtyFive
      (Nat.succ_le_succ (Nat.zero_le _))).mp ok))

end Omega.RationalArcCamera
