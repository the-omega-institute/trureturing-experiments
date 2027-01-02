import D5.S0.Rewriting.TypedSKRunCode
import D5.S0.Rewriting.TypedSKCheckNetwork

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSK (Ty Term identity)
open D5.S0.Rewriting.TypedSKCodec (Bits Result encodeInput decodeInput checkInput encodeResult)
open D5.S0.Rewriting.TypedSKProofAcceptance (Target)
open D5.S0.Rewriting.TypedSKValueCodec (packRun)
open D5.S0.Rewriting.TypedSKCheckNetwork (network)

namespace BooksMSourceControls

-- Same literal target as k2-instance-05.
private def checker : Target 4008 := ⟨network, .bits⟩

private inductive WalkResult where
  | exhausted (last : Config)
  | fault (tickNumber : Nat) (before : Config) (reason : Fault)
  | halted (continued : Nat) (before : Config) (decision : Bool) (tape : Tape)

private def walk (p : Program 4008) : Nat → Nat → Config → WalkResult
  | 0, _, c => .exhausted c
  | fuel + 1, continued, c =>
    match tick p c with
    | .next next => walk p fuel (continued + 1) next
    | .invalid fault => .fault (continued + 1) c fault
    | .halt decision tape => .halted continued c decision tape

private theorem walk_halt (p : Program 4008) (fuel spent : Nat)
    (c : Config) {n : Nat} {before : Config} {decision : Bool} {tape : Tape}
    (h : walk p fuel spent c = .halted n before decision tape) :
    spent ≤ n ∧ Advances p (n - spent) c before ∧ tick p before = .halt decision tape := by
  induction fuel generalizing spent c with
  | zero => simp [walk] at h
  | succ fuel ih =>
    cases ht : tick p c with
    | next next =>
      rw [walk, ht] at h
      obtain ⟨bound, steps, halted⟩ := ih (spent + 1) next h
      have count : n - spent = (n - (spent + 1)) + 1 := by omega
      refine ⟨by omega, ?_, halted⟩
      rw [count]
      exact .more ht steps
    | invalid e => simp [walk, ht] at h
    | halt b t =>
      rw [walk, ht] at h
      cases h
      exact ⟨Nat.le_refl _, by rw [Nat.sub_self]; exact .zero _, ht⟩

private theorem run_along {p : Program 4008} {n : Nat} {c last : Config}
    (h : Advances p n c last) (remaining : Nat) :
    run p (n + remaining) c = run p remaining last := by
  induction h with
  | zero c => simp
  | @more n c next last move steps ih =>
    rw [show n + 1 + remaining = (n + remaining) + 1 by omega, run, move]
    exact ih

theorem adjacent_budgets (p : Program 4008) (fuel : Nat)
    (c : Config) {n : Nat} {before : Config} {decision : Bool} {tape : Tape}
    (h : walk p fuel 0 c = .halted n before decision tape) :
    run p n c = none ∧ run p (n + 1) c = some (.inr (decision, tape)) := by
  obtain ⟨_, steps, halted⟩ := walk_halt p fuel 0 c h
  simp only [Nat.sub_zero] at steps
  exact ⟨by simpa [run] using run_along steps 0, by rw [run_along steps 1, run, halted]⟩

#print axioms adjacent_budgets

private def a : Ty := .atom 0
private def b : Ty := .arr a a
private def wrongK : Term := .app (.app (.s a b a) (.k a b)) (.k a b)

private structure Sample where
  name : String
  input : String
  canonicalControl : Bits
  expected : Result
  expectedDecision : Bool
  expectedPayload : String
  historical : Option Nat

private def samples : List Sample :=
  [⟨"trailing", "11001000", encodeInput [] (.var 0) ++ [false], .malformed, false, "00", none⟩,
   ⟨"identity-b", "110000000000010000000000100000000001001000000000011000000000000100000000001000000000010010111010000000000100000000001011101", encodeInput [] (identity b),
     .accepted (.arr b b), true, "10000000000100000000001001", some 867336⟩,
   ⟨"last-k", "1100000000000000010000100000000000000001011101000000000000001011101", encodeInput [] wrongK, .rejected, false, "01", some 262219⟩]

private def parseBits (input : String) : Option Bits :=
  input.toList.mapM fun ch =>
    if ch == '0' then some false else if ch == '1' then some true else none

private def bitText (bits : Bits) : String :=
  String.ofList (bits.map fun bit => if bit then '1' else '0')

private def tapeText (cells : List Word) : String :=
  String.intercalate "," (cells.map fun word => toString word.val)

private def saveTape (path : String) (tape : Tape) : IO Unit :=
  IO.FS.writeFile path s!"side\tlength\tcells_nearest_head_first\nleft\t{tape.left.length}\t{tapeText tape.left}\nright\t{tape.right.length}\t{tapeText tape.right}\n"

private def bound : Nat := 1000000

private def measure (s : Sample) : IO Unit := do
  let some input := parseBits s.input
    | throw (IO.userError s!"{s.name}: invalid input literal")
  unless input == s.canonicalControl && checkInput input == s.expected &&
      bitText (encodeResult s.expected) == s.expectedPayload do
    throw (IO.userError s!"{s.name}: literal or checked prediction differs")
  let start := checker.initial input
  unless start.state.val == 0 && start.tape.left.isEmpty &&
      start.tape.right.map Fin.val == input.map (fun bit => if bit then 2 else 1) do
    throw (IO.userError s!"{s.name}: original .bits loader differs")
  IO.FS.writeFile (s.name ++ ".bits") (s.input ++ "\n")
  saveTape (s.name ++ ".initial.tsv") start.tape
  IO.println s!"input {s.name} bits={input.length} initial={start.tape.size} q={start.state.val} scan={start.tape.scan.val} cap={bound} historical={s.historical}"
  let t0 ← IO.monoNanosNow
  let result := walk checker.program bound 0 start
  let t1 ← IO.monoNanosNow
  match result with
  | .exhausted endState =>
    saveTape (s.name ++ ".exhausted.tsv") endState.tape
    throw (IO.userError s!"{s.name}: no halt by {bound}, q={endState.state.val}")
  | .fault tickNumber before fault =>
    saveTape (s.name ++ ".fault.tsv") before.tape
    let kind := match fault with | .state => "state" | .symbol => "symbol"
    throw (IO.userError s!"{s.name}: first {kind} fault at {tickNumber}, q={before.state.val}, scan={before.tape.scan.val}")
  | .halted continued before decision tape =>
    let budget := continued + 1
    saveTape (s.name ++ ".terminal.tsv") tape
    unless budget < bound && before.tape.left == tape.left && before.tape.right == tape.right do
      throw (IO.userError s!"{s.name}: boundary or halt tape differs at {budget}")
    let some decoded := decodeTape tape
      | throw (IO.userError s!"{s.name}: unrecognized terminal symbol at {budget}")
    let payload := decoded.output
    unless decision == s.expectedDecision && bitText payload == s.expectedPayload do
      throw (IO.userError s!"{s.name}: observed ({decision}, {bitText payload}) at {budget}")
    IO.println s!"halt {s.name} budget={budget} short={continued} short_result=none decision={decision} payload={bitText payload} packed={packRun (.ok (decision, payload))} q={before.state.val} scan={before.tape.scan.val} left={tape.left.length} right={tape.right.length} terminal={tape.size} tick_scan_ns={t1 - t0}"

def runControls : IO Unit :=
  samples.forM measure

end BooksMSourceControls

def main : IO Unit := BooksMSourceControls.runControls
