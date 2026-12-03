module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.BargmannGram.Coordinates
public import OmegaWeightedPrimeClock

/-! Ordered integral gates selected by two quadratic prime-error records. -/
noncomputable section
@[expose] public section

namespace Omega.QuadraticClockHexagram

open Geometry.BargmannGram
open WeightedPrimeClock

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Int.subNatNat
set_option exponentiation.threshold 3000

structure OriginalRegisters (d s₃ s₅ : Nat) : Prop where
  two : Eq (eulerResidue 2 d) 1
  three : Eq (eulerResidue 3 d) s₃
  five : Eq (eulerResidue 5 d) s₅
  seven : Eq (eulerResidue 7 d) 1
  eleven : Eq (eulerResidue 11 d) 1
  thirteen : Eq (eulerResidue 13 d) 1

theorem twoCharacterRecords :
    And (OriginalRegisters 1559 1 1) (OriginalRegisters 607 606 606) :=
  ⟨⟨rfl, rfl, rfl, rfl, rfl, rfl⟩, ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩⟩

theorem secondModulus :
    And (Eq ((607 : Nat).mod 8) 7) (Eq (passesTrialDivisions 607 23) Bool.true) :=
  ⟨rfl, rfl⟩

def a : Quad4 := ⟨Int.one, Int.one, Int.one, Int.one⟩
def b : Quad4 := ⟨Int.one, Int.one, Int.one.neg, Int.one.neg⟩
def minusI : Quad4 := ⟨Int.zero, Int.one.neg, Int.zero, Int.zero⟩
def minusK : Quad4 := ⟨Int.zero, Int.zero, Int.zero, Int.one.neg⟩

/-- Both rotors are stored as twice their unit quaternion.
    Equality here witnesses exact integral division of the product by four. -/
def IntegralStep (left source target : Quad4) : Prop :=
  Eq ((left.mul source).mul a.conj) (target.scale (Int.ofNat 4))

theorem bThenA : And (IntegralStep b Quad4.one minusK) (IntegralStep a minusK minusI) :=
  ⟨rfl, rfl⟩

theorem aThenB : And (IntegralStep a Quad4.one Quad4.one) (IntegralStep b Quad4.one minusK) :=
  ⟨rfl, rfl⟩

theorem orthogonalFinalRays :
    And (Eq minusI.normSq 1) (And (Eq minusK.normSq 1) (Eq (minusI.dot minusK) Int.zero)) :=
  ⟨rfl, rfl, rfl⟩

end Omega.QuadraticClockHexagram
