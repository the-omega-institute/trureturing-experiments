import CountedTerminalLower
import SeedNine
import ExactJoin
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 155000

namespace D5.S0.Computability.WordNetwork.Q6After500

open BiTagInput BiTagTM0Ring BiTagPhases
open Turing PartrecToTM2
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (table)
open TerminalOnlyObstruction (afterMoves)
open private encode_after_moves from SelectedPinned
open private then_word from BatchContinue

theorem fixedRequestTerminalIndexFloor :
    ∃ (startSteps steps : Nat) (tagReadyConfig printConfig : Config),
      Advances table startSteps (S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance.initial request)
        tagReadyConfig ∧
      Advances table steps tagReadyConfig printConfig ∧
      34305711676939212176 ≤ steps ∧ 2^64 < steps ∧
      ∀ objects, steps ≤ 55 * objects → 623740212307985676 ≤ objects := by
  obtain ⟨absolute, absolutePath⟩ := absolute_prefix
  obtain ⟨K,v,high,first,a,d,i,j,u,w,c₁,c₂,s,launch,boundary,label,lo,pos,earlier,succeeded,_,_⟩ :=
    first_success_physical
  obtain ⟨n,m,out,k,positive,lower,native,label₂,halted,ring,read⟩ :=
    native_finish v s d j label boundary
  obtain ⟨c₃,mid,lo₃,continued⟩ := physical_span m (.scan j) (.scan k)
    (sync j (encodeTape d.2)).2 (sync k (encodeTape out.2)).2 ring w
  obtain ⟨c₄,space,hi,selected⟩ := marked_final k (encodeTape out.2) mid halted
  obtain ⟨steps,marks,data,lowerSteps,overflow,objects,print⟩ :=
    terminalTagRightEntryFloor (encodeTape out.2) space
      NativeCount.ProbeSeedNine.lower_110
  have terminalTagPath := encode_after_moves (afterMoves_add continued selected)
  have afterMarker := then_word (then_word earlier succeeded) terminalTagPath
  exact ⟨_, steps, _, _, then_word absolutePath afterMarker, encode_after_moves print,
    lowerSteps, overflow, objects⟩

#print axioms fixedRequestTerminalIndexFloor
end D5.S0.Computability.WordNetwork.Q6After500
