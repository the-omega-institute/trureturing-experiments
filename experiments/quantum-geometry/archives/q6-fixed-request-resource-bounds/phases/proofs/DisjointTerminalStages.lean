import CountedTerminalLower
import SeedNine
import OriginalReadoutFloor
import OriginalHalt
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 155000

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagInput BiTagTM0Ring BiTagPhases
open Turing PartrecToTM2
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (table observation)
open TerminalOnlyObstruction (afterMoves)
open private encode_after_moves from SelectedPinned
open private then_word from BatchContinue
open private at_least from StopBudget

theorem disjointTerminalStages (r : Nat) (length : r ≤ 127) :
    ∃ (loadSteps probeSteps finishSteps indexSteps spent : Nat)
      (afterProbe atTag atPrint : Config) (output : Tape),
      Advances table loadSteps startConfig (wordAfter marker2128) ∧
      Advances table probeSteps (wordAfter marker2128) afterProbe ∧
      Advances table finishSteps afterProbe atTag ∧
      Advances table indexSteps atTag atPrint ∧
      (2 : Nat) ^ ((2 : Nat) ^ (r+3)) < probeSteps ∧
      34305711676939212176 ≤ indexSteps ∧
      loadSteps + probeSteps + finishSteps + indexSteps < spent + 1 ∧
      observation output = some requested ∧
      (∀ budget ≤ spent, run table budget startConfig = none) ∧
      ∀ extra, run table (spent+1+extra) startConfig = some (.inr (true,output)) := by
  obtain ⟨_, absolutePath⟩ := absolute_prefix
  obtain ⟨K,v,_,threshold,a,d,i,j,u,w,c₁,c₂,s,launch,boundary,label,lo,pos,
    earlier,succeeded,_,_⟩ := first_success_physical
  have found := threshold K
  rw [ite_eq_left (Nat.le_refl _)] at found
  have probeBound : (2 : Nat) ^ ((2 : Nat) ^ (r+3)) < c₁+c₂ := by
    have spent := Roadmap45.OriginalReadoutFloor.original_readout_requires_more r K v length found
    exact spent.trans_le (by omega)
  obtain ⟨n,m,out,k,positive,lower,native,label₂,halted,ring,read⟩ :=
    native_finish v s d j label boundary
  obtain ⟨c₃,mid,lo₃,continued⟩ := physical_span m (.scan j) (.scan k)
    (sync j (encodeTape d.2)).2 (sync k (encodeTape out.2)).2 ring w
  obtain ⟨c₄,space,hi,selected⟩ := marked_final k (encodeTape out.2) mid halted
  obtain ⟨steps,_,_,indexBound,_,_,print⟩ :=
    terminalTagRightEntryFloor (encodeTape out.2) space NativeCount.ProbeSeedNine.lower_110
  have throughProbe := then_word earlier succeeded
  have throughFinish := encode_after_moves (afterMoves_add continued selected)
  have throughIndex := encode_after_moves print
  have untilPrint := then_word (then_word (then_word absolutePath throughProbe) throughFinish) throughIndex
  obtain ⟨_,spent,_,t,_,_,_,_,through,stop,_,decision,early,late⟩ := original_absolute_first
  have budgetBound := Nat.lt_succ_of_le (at_least untilPrint through stop)
  exact ⟨_, _, _, steps, spent, _, _, _, t, absolutePath, throughProbe, throughFinish, throughIndex,
    probeBound, indexBound, budgetBound, decision, early, late⟩

#print axioms disjointTerminalStages
end D5.S0.Computability.WordNetwork.Q6After500
