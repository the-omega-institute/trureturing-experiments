import RawLoaded

set_option autoImplicit false

namespace Roadmap45.IndexedWindow

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (raw Γ root)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKExecutableAcceptance (checkingTarget checker_replay)
open TypedSKProofAcceptance (readRun ReadError)
open RandomAccessTape (Window IndexedAdvances)

theorem initial_source :
    let bs := encodeInput Γ root
    Config.mk (checkingTarget.initial bs).state (initialWindow bs).toTape = checkingTarget.initial bs := by
  intro bs
  unfold initialWindow
  have fit : 128 + (checkingTarget.initial bs).tape.right.length ≤ 256 := by
    change 128 + (bs.map (fun b => if b then (2 : Word) else 1)).length ≤ 256
    rw [List.length_map]
    exact Nat.le_trans (Nat.add_le_add_left P4RawFastFrame.fixed_input_output.2.2.1.le 128) (by decide)
  rw [Window.place_exact _ _ _ (by change 0 ≤ 128; decide) fit]

/-- Check the full trace against the original input and original observation.
The trace and final halt are hypotheses, not extra data supplied to the Code. -/
theorem request_observation {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w)
    (b : Bool) (halt : RandomAccessTape.tick checkingTarget.program q w = .halt b w) :
    (∀ k ≤ n, readRun checkingTarget k (encodeInput Γ root) = .error .fuel) ∧
    ∀ extra : Nat, (runPrefix (n+1+extra)).eval raw =
      Part.some (frame (if b then 5 else 4) 0 w) ∧
    run checkingTarget.program (n+1+extra) (checkingTarget.initial (encodeInput Γ root)) =
      some (.inr (b,w.toTape)) ∧
    readRun checkingTarget (n+1+extra) (encodeInput Γ root) =
      (match decodeTape w.toTape with
       | none => .error .unreadableTape
       | some t => .ok (b,t.output)) := by
  have length := P4RawFastFrame.fixed_input_output.2.2.1.trans_le (by decide : 50 ≤ 64)
  have budgets := trace.first_halt (initial_valid _ length).1 halt
  rw [initial_source] at budgets
  constructor
  · intro k small
    rw [readRun, budgets.1 k small]
    rfl
  · intro extra
    refine ⟨request_halt trace b halt extra, budgets.2 extra, ?_⟩
    rw [readRun, budgets.2 extra]
    rfl

theorem request_accepted {n : Nat} {q : Word} {w : Window}
    (trace : IndexedAdvances checkingTarget.program n
      (checkingTarget.initial (encodeInput Γ root)).state (initialWindow (encodeInput Γ root)) q w)
    (halt : RandomAccessTape.tick checkingTarget.program q w = .halt true w)
    (a : TypedSK.Ty) (out : Complexity.Tape)
    (decoded : decodeTape w.toTape = some out)
    (result : out.output = encodeResult (.accepted a)) :
    TypedSK.HasType Γ root a := by
  apply (checker_replay Γ root a).mp
  refine ⟨n+1+0, ?_⟩
  rw [((request_observation trace true halt).2 0).2.2, decoded]
  exact congrArg (fun bits => Except.ok (true,bits)) result

#print axioms request_observation
#print axioms request_accepted
end Roadmap45.IndexedWindow
