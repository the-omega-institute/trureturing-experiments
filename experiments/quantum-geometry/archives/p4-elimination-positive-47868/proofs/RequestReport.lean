import OutputReader
import WindowCapacity
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (raw Γ root A)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKValueCodec (packRun)
open TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (Window IndexedAdvances)
open private comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private Scalar.code Scalar.correct from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM

/-- The diagnostic budget is a parameter of this Code. The only data input
is the raw request. The answer is the exact checker receipt, not a preloaded
tape. This program is defined for the five-bit result convention. -/
def receipt (n : Nat) : Nat.Partrec.Code :=
  .pair (Scalar.code (constant n)) (.comp observation (runPrefix n))

theorem receipt_exact {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w)
    (halt : RandomAccessTape.tick checkingTarget.program q w = .halt true w)
    (present : 5 < w.rightLen)
    (symbols : ∀ j : Fin (encodeResult (.accepted A)).length,
      w.read (w.pos+j.val) = bitWord (encodeResult (.accepted A))[j.val])
    (delimiter : w.read (w.pos+5) = 3) :
    (receipt (n+1)).eval raw =
      Part.some (Nat.pair (n+1) (packRun (.ok (true,encodeResult (.accepted A))))) := by
  have len := P4RawFastFrame.fixed_input_output.2.2.1.trans_le (by decide : 50 ≤ 64)
  obtain ⟨_,inv,size⟩ := advance_exact trace (initial_valid _ len).1 (initial_valid _ len).2
  have read := observation_exact w inv size true (encodeResult (.accepted A))
    (by decide +kernel) present symbols delimiter
  have terminal := request_halt trace true halt 0
  rw [Nat.add_zero] at terminal
  rw [receipt, pair_eval, comp_eval, terminal, Part.bind_some, read, Scalar.correct,
    constant_value, Part.bind_some, Part.map_some]

theorem receipt_live {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w) :
    (receipt n).eval raw = Part.some (Nat.pair n 0) := by
  rw [receipt, pair_eval, comp_eval, request_prefix trace, Part.bind_some,
    observation_live, Scalar.correct, constant_value, Part.bind_some, Part.map_some]

theorem reported_number :
    packRun (.ok (true,encodeResult (.accepted A))) = 966 ∧
    Nat.pair 133425 (packRun (.ok (true,encodeResult (.accepted A)))) = Nat.pair 133425 (Nat.pair 5 31) :=
  by decide +kernel

#print axioms receipt_live
#print axioms receipt_exact
#print axioms reported_number
end Roadmap45.IndexedWindow
