import RawFastFrame
import LoadedReplay
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (raw Γ root)
open TypedSKCodec (encodeInput)
open TypedSKValueCodec (packInput)
open TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (Window IndexedAdvances)
open private Scalar.code Scalar.correct comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM

/-- The prefix length is part of the diagnostic program. It has a single input,
the original request. Neither the subject nor a tape is supplied at runtime. -/
def runPrefix (n : Nat) : Nat.Partrec.Code :=
  .comp fromOriginal (.pair P4RawFastFrame.produce (Scalar.code (constant n)))

theorem request_input (n : Nat) :
    (runPrefix n).eval raw =
      fromOriginal.eval (packInput (encodeInput Γ root,n)) := by
  rw [runPrefix, comp_eval, pair_eval, P4RawFastFrame.original_frame, Scalar.correct,
    constant_value, Part.bind_some, Part.map_some, Part.bind_some]
  rfl

theorem request_prefix {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w) :
    (runPrefix n).eval raw = Part.some (frame 0 q.val w) := by
  rw [request_input]
  exact original_prefix (P4RawFastFrame.fixed_input_output.2.2.1.trans_le (by decide)) trace

theorem request_halt {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w)
    (b : Bool) (halt : RandomAccessTape.tick checkingTarget.program q w = .halt b w) (extra : Nat) :
    (runPrefix (n+1+extra)).eval raw = Part.some (frame (if b then 5 else 4) 0 w) := by
  rw [request_input]
  exact original_halt (P4RawFastFrame.fixed_input_output.2.2.1.trans_le (by decide)) trace b halt extra

#print axioms request_prefix
#print axioms request_halt
end Roadmap45.IndexedWindow
