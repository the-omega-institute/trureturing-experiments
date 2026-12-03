module
prelude
import all OmegaInit.Prelude
public import OmegaInit.Data.Nat.Basic

/-! Exact residues of two quadratic prime-error preparations. -/
noncomputable section
@[expose] public section

namespace Omega.WeightedPrimeClock

set_option exponentiation.threshold 3000

def eulerResidue (p d : Nat) : Nat :=
  (p.pow ((d.sub 1).div 2)).mod d

def passesTrialDivisions (d count : Nat) : Bool :=
  Nat.rec Bool.true
    (fun i previous => Bool.rec previous Bool.false ((d.mod i.succ.succ).beq 0)) count

structure SmallPrimesSplit (d : Nat) : Prop where
  two : Eq (eulerResidue 2 d) 1
  three : Eq (eulerResidue 3 d) 1
  five : Eq (eulerResidue 5 d) 1
  seven : Eq (eulerResidue 7 d) 1
  eleven : Eq (eulerResidue 11 d) 1
  thirteen : Eq (eulerResidue 13 d) 1

theorem firstSixSplit : And (SmallPrimesSplit 1559) (SmallPrimesSplit 5711) :=
  ⟨⟨rfl, rfl, rfl, rfl, rfl, rfl⟩, ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩⟩

theorem separateAtSeventeen :
    And (Eq (eulerResidue 17 1559) 1558) (Eq (eulerResidue 17 5711) 1) :=
  ⟨rfl, rfl⟩

theorem trialDivisions :
    And (Eq (passesTrialDivisions 1559 38) Bool.true)
        (Eq (passesTrialDivisions 5711 74) Bool.true) := ⟨rfl, rfl⟩

theorem residueClasses :
    And (Eq ((1559 : Nat).mod 8) 7) (Eq ((5711 : Nat).mod 8) 7) := ⟨rfl, rfl⟩

end Omega.WeightedPrimeClock
