module
prelude
import all OmegaInit.Data.Int.Basic
public import OmegaMath.Geometry.BargmannGram.Coordinates
public import OmegaWeightedPrimeClock

/-! Directly measured quadratic signs and identical outputs of two Taiji routes. -/
noncomputable section
@[expose] public section

namespace Omega.PrimeTaijiRoutes

open Geometry.BargmannGram
open WeightedPrimeClock

set_option allowUnsafeReducibility true
attribute [local semireducible] Omega.Int.subNatNat
set_option exponentiation.threshold 3000

/-- Euler's criterion on the nonramified primes used in the experiment. -/
def sign (p d : Nat) : Int :=
  Bool.rec Int.one.neg Int.one ((eulerResidue p d).beq 1)

def trigram (d p q r : Nat) : Quad4 := ⟨Int.one, sign p d, sign q d, sign r d⟩

def outer : Quad4 := ⟨Int.zero, Int.one, Int.zero, Int.one.neg⟩
def sArc : Quad4 := ⟨Int.one, Int.zero, Int.one, Int.zero⟩

/-- Integer numerator with common denominator four times the square root of two. -/
def gate (firstPrime d : Nat) (route : Quad4) : Quad4 :=
  (((trigram d firstPrime 3 5).mul route).mul (trigram d 7 11 13).conj)

def sameOutput : Quad4 := ⟨Int.zero, Int.ofNat 4, Int.zero, Int.ofNat 4⟩

theorem originalCollision :
    And (Eq (gate 2 31 outer) sameOutput) (Eq (gate 2 151 sArc) sameOutput) :=
  ⟨rfl, rfl⟩

theorem extendedCollision :
    And (Eq (gate 17 823 outer) sameOutput) (Eq (gate 17 463 sArc) sameOutput) :=
  ⟨rfl, rfl⟩

theorem originalWindow :
    And (Eq (trigram 31 2 3 5) (trigram 151 2 3 5))
      (And (Eq (sign 7 31) Int.one) (Eq (sign 7 151) Int.one.neg)) :=
  ⟨rfl, rfl, rfl⟩

theorem extendedWindow :
    And (Eq (trigram 823 2 3 5) (trigram 463 2 3 5))
      (And (Eq (sign 7 823) (sign 7 463)) (And (Eq (sign 11 823) (sign 11 463))
      (And (Eq (sign 13 823) Int.one) (Eq (sign 13 463) Int.one.neg)))) :=
  ⟨rfl, rfl, rfl, rfl, rfl⟩

def admissibilityCheck (d divisors : Nat) : Prop :=
  And (Eq (d.mod 8) 7) (Eq (passesTrialDivisions d divisors) Bool.true)

theorem moduli :
    And (admissibilityCheck 31 4) (And (admissibilityCheck 151 11)
      (And (admissibilityCheck 823 27) (admissibilityCheck 463 20))) :=
  ⟨⟨rfl, rfl⟩, ⟨rfl, rfl⟩, ⟨rfl, rfl⟩, ⟨rfl, rfl⟩⟩

end Omega.PrimeTaijiRoutes
