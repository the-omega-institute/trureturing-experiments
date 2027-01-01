import LoadedPrefixLower
import StrongTerminalBudget
import JoinedTerminalFloors
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace D5.S0.Computability.WordNetwork.Q6After500

open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (pack table observation)
open private then_word from BatchContinue
open private at_least from StopBudget
open private firstHaltSame from JoinedTerminalFloors

private theorem add_disjoint_lower {loadMin probeMin load probe finish index spent : Nat}
    (loading : loadMin ≤ load) (probing : probeMin < probe)
    (indexing : 34305711676939212176 ≤ index)
    (fits : load + probe + finish + index ≤ spent) :
    loadMin + probeMin + finish + 34305711676939212176 < spent+1 := by omega

theorem fixedOriginalAllPhasesFloor (packed : Nat) (encoded : packed = pack request)
    (positive : 0 < packed) (r : Nat) (width : r ≤ 127) :
    ∃ (finish spent : Nat) (out : Tape),
      7 * 2^packed + (2 : Nat) ^ ((2 : Nat) ^ (r+3)) + finish +
        34305711676939212176 < spent+1 ∧
      4 * ((2 : Nat) ^ ((2 : Nat) ^ 952) + 4) ≤ out.right.length ∧
      out.left = [] ∧ observation out = some requested ∧
      (∀ budget ≤ spent, run table budget startConfig = none) ∧
      ∀ extra, run table (spent+1+extra) startConfig = some (.inr (true,out)) := by
  obtain ⟨_, loaded, loadPath⟩ := loadedPrefixLower packed encoded positive
  obtain ⟨_, _, finish, _, _, _, _, _, _, _, probePath, finishPath, indexPath,
    probing, indexing, _, _, _, _⟩ := disjointTerminalStages r width
  have fullPrefix := then_word (then_word (then_word loadPath probePath) finishPath) indexPath
  obtain ⟨_,spent,_,out,_,_,_,_,walk,stop,_,_,early,late⟩ := original_absolute_first
  have time := add_disjoint_lower loaded probing indexing (at_least fullPrefix walk stop)
  obtain ⟨_,_,strongSpent,strongOut,_,strongRight,leftEmpty,decision,strongEarly,strongLate⟩ :=
    originalStrongTerminalBudget r width
  have joined := firstHaltSame table startConfig early strongEarly (late 0) (strongLate 0)
  exact ⟨finish,strongSpent,strongOut,joined.1 ▸ time,strongRight,leftEmpty,decision,strongEarly,strongLate⟩

theorem fixedOriginalPackedPositive : 0 < pack request := by decide +kernel

#print axioms fixedOriginalAllPhasesFloor
#print axioms fixedOriginalPackedPositive
end D5.S0.Computability.WordNetwork.Q6After500
