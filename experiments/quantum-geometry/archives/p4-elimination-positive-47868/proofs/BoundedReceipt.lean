import RawBounded
import ObservationHit
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open D5.S0.Rewriting.P4Radix.Checker.Wide (evaln_comp_frame)
open D5.S0.Rewriting.P4Radix.LoadCheck (Hit B)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.LoadedCap (bits packed cap subject lastBudget)
open P4PreparedEliminationRoot (raw A)
open TypedSKCodec (encodeResult)
open private Scalar.code from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private follows_states from ReplayCapInduction

theorem numericReceipt (n : Nat) (q : Nat → Word) (w : Nat → Window)
    (within : n+1 ≤ lastBudget)
    (startQ : q 0 = (checkingTarget.initial bits).state)
    (startW : w 0 = initialWindow bits)
    (path : ∀ i < n, RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1)))
    (halt : RandomAccessTape.tick checkingTarget.program (q n) (w n) = .halt true (w n))
    (present : 5 < (w n).rightLen)
    (symbols : ∀ j : Fin (encodeResult (.accepted A)).length,
      (w n).read ((w n).pos+j.val) = bitWord (encodeResult (.accepted A))[j.val])
    (delimiter : (w n).read ((w n).pos+5) = 3)
    (produced : P4RawFastFrame.produce.evaln cap raw = some subject) :
    (receipt (n+1)).evaln cap raw = some (Nat.pair (n+1) 966) := by
  have trace := follows_states checkingTarget.program n q w path
  rw [startQ, startW] at trace
  have length : bits.length ≤ 64 := by decide +kernel
  obtain ⟨inv,size⟩ := initial_valid _ length
  obtain ⟨_,inv',size'⟩ := advance_exact trace inv size
  have digits := alphabet_trace trace (alphabet_start bits)
  have read := observationAtCap (w n) inv' size' digits true (encodeResult (.accepted A))
    (by decide +kernel) present symbols delimiter
  rw [reported_number.1] at read
  have report := (raw_first_halt n q w true within startQ startW path halt produced).2.2
  have observe : (Code.comp observation (runPrefix (n+1))).evaln cap raw = some 966 := by
    rw [evaln_comp_frame, report]
    exact read
  have fit : B 1024 raw := by unfold B; decide +kernel
  have margin : enough cap := by unfold enough cap; decide +kernel
  have count : n+1 < 2^24 := within.trans_lt (by decide)
  have clock := fixed margin fit count
  rw [Hit, constant_value] at clock
  have allowed : raw ≤ cap-1 := by unfold cap; decide +kernel
  rw [receipt, show cap = (cap-1)+1 from by unfold cap; omega, Code.evaln.eq_6]
  simp only [Nat.sub_add_cancel (by unfold cap; omega : 1 ≤ cap), allowed,
    Option.bind_eq_bind, observe, clock, Option.map_eq_map, Option.map_some]
  rfl

theorem exactCheckerReceipt :
    Nat.pair 133425 966 = Nat.pair 133425
      (Nat.pair 5 (TypedSKValueCodec.bitCode (encodeResult (.accepted A)))) := by decide +kernel

#print axioms numericReceipt
#print axioms exactCheckerReceipt
end Roadmap45.IndexedWindow.Bounded
