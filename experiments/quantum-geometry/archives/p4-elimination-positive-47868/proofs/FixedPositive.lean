import CheckPair
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open P4PreparedEliminationRoot (raw rows Γ A)
open TypedSKCodec (encodeResult)
open RandomAccessTape (Window)
open Roadmap45.LoadedCap (bits packed)
open Roadmap45.GuardBounds (cap subject physical reportArg originalReportRest)
open Roadmap45.IndexedWindow.L2 (fixture LiveTrace)
open private follows_states from ReplayCapInduction

def positive : Nat.Partrec.Code := GuardBounds.full originalReportRest bothReceipts

/-- The original fixed positive request. The physical receiver, the
negative branch and the search for an arbitrary budget are separate. -/
theorem exact_positive {w : Nat → Window} {q : Nat → Word}
    {last : Word} {final : Window}
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < 133424, RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (halt : RandomAccessTape.tick checkingTarget.program (q 133424) (w 133424) =
      .halt true (w 133424))
    (present : 5 < (w 133424).rightLen)
    (symbols : ∀ j : Fin (encodeResult (.accepted A)).length,
      (w 133424).read ((w 133424).pos+j.val) = bitWord (encodeResult (.accepted A))[j.val])
    (delimiter : (w 133424).read ((w 133424).pos+5) = 3)
    (trace : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (L2.initialWindow fixture) last final)
    (ended : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final)
    (identity : (NormalReadout.output 50).evaln cap
      (Nat.pair LoadedCap.subject (frame 5 0 final)) = some (Nat.pair 5 LoadedCap.subject))
    (table : P4RawTwoRoundReport.prepare.evaln cap raw = some (P4TwoRoundReport.input rows Γ raw))
    (rule : P4TwoRoundReport.produce.evaln cap (P4TwoRoundReport.input rows Γ raw) =
      some 59798117134137131615447479306)
    (frameResult : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (widthResult : ContextWidthRepair.widthCode.evaln cap raw = some 38)
    (wire : Nat) (guardResult : (GuardedWire.run 6).evaln cap physical = some wire) :
    positive.evaln cap raw = some wire := by
  have replay := Bounded.k2_numeric_halt 133424 q w true (by decide) startQ startW path halt
  have live := follows_states checkingTarget.program 133424 q w path
  rw [startQ, startW] at live
  have length : bits.length ≤ 64 := by decide +kernel
  obtain ⟨inv,size⟩ := initial_valid _ length
  obtain ⟨_,inv',size'⟩ := advance_exact live inv size
  have observed := Bounded.observationAtCap (w 133424) inv' size'
    (alphabet_trace live (alphabet_start bits)) true (encodeResult (.accepted A))
    (by decide +kernel) present symbols delimiter
  rw [reported_number.1] at observed
  have both := both_exact replay.2.2.2 observed (NormalReadout.endpoint_exact trace ended) identity
  exact GuardBounds.original_full_exact bothReceipts wire table rule frameResult widthResult both guardResult

#print axioms exact_positive
end Roadmap45.IndexedWindow
