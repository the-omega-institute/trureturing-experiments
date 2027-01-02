import D5.S0.Rewriting.TypedSKProofEvidence

set_option autoImplicit false

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSK (Ty Term infer)
open TypedSKCodec (Bits encodeInput decodeInput encodeResult)
open TypedSKProofSearch (formulas trace search)
open TypedSKProofEvidence (extractTerm extract)
open TypedSKProofAcceptance (Target readRun)
open TypedSKExecutableAcceptance (accept checkingTarget normalizingTarget)

private def a : Ty := .atom 0
private def b : Ty := .atom 1
private def c : Ty := .atom 2
private def premise : Ty := .arr a (.arr a b)
private def good : Ty := .arr premise (.arr a b)
private def bad : Ty := .arr premise (.arr a c)

private def formula : Ty → String
  | .atom i => toString i
  | .arr x y => s!"({formula x}>{formula y})"

private def term : Term → String
  | .var i => s!"v{i}"
  | .k x y => s!"K[{formula x},{formula y}]"
  | .s x y z => s!"S[{formula x},{formula y},{formula z}]"
  | .app f x => s!"({term f} {term x})"

private def frame (bits : Bits) : String :=
  String.ofList (bits.map fun bit => if bit then '1' else '0')

private def words (xs : List Word) : String := reprStr (xs.map Fin.val)

private def boundedFirst {n : Nat} (p : Program n) :
    Nat → Nat → Config → Option (Nat × Config × Outcome)
  | 0, _, _ => none
  | left + 1, used, state =>
    match tick p state with
    | .next next => boundedFirst p left (used + 1) next
    | terminal => some (used + 1, state, terminal)

private def observe {n : Nat} (machine : Target n) (input : Bits)
    (name : String) (cap : Nat) : IO (Option (Nat × Bits)) := do
  let initial := machine.initial input
  IO.println s!"{name} initial_state={initial.state.val} initial_scan={initial.tape.scan.val} initial_left={words initial.tape.left} initial_right={words initial.tape.right}"
  let start ← IO.monoMsNow
  let result := boundedFirst machine.program cap 0 initial
  let elapsed ← IO.monoMsNow
  match result with
  | none =>
    IO.println s!"{name} cap={cap} terminal=none scan_ms={elapsed-start}"
    unless (run machine.program cap initial).isNone do
      throw (IO.userError s!"{name}: bounded scan and original run disagree")
    return none
  | some (budget, before, .halt true last) =>
    IO.println s!"{name} cap={cap} first={budget} pre_state={before.state.val} pre_scan={before.tape.scan.val} terminal_cells={last.size} scan_ms={elapsed-start}"
    IO.println s!"{name} terminal_left={words last.left} terminal_right={words last.right}"
    let some (.inr (true, same)) := run machine.program budget initial
      | throw (IO.userError s!"{name}: original run lacks a true halt")
    unless same.left == last.left && same.right == last.right &&
        before.tape.left == last.left && before.tape.right == last.right do
      throw (IO.userError s!"{name}: complete tapes disagree")
    let .ok (true, bits) := readRun machine budget input
      | throw (IO.userError s!"{name}: original readRun fails")
    let .error .fuel := readRun machine (budget - 1) input
      | throw (IO.userError s!"{name}: one fewer tick did not exhaust")
    IO.println s!"{name} output_bits={bits.length} output={frame bits} below=exhausted full_run_tape=equal"
    return some (budget, bits)
  | some (budget, _, .halt false _) =>
    throw (IO.userError s!"{name}: false halt at {budget}")
  | some (budget, _, .invalid _) =>
    throw (IO.userError s!"{name}: original machine fault at {budget}")
  | some (_, _, .next _) =>
    throw (IO.userError s!"{name}: bounded walk returned continuation")

private def inspect (label : String) (goal : Ty) (expected : Bool) : IO Unit := do
  let count := (formulas [] goal).length
  let table := (trace [] goal).length
  let verdict := search [] goal
  IO.println s!"{label} Gamma=[] goal={formula goal} formulas={count} state_bound={count * 2^count} trace_entries={table} expected={expected} search={verdict}"
  unless verdict == expected do
    throw (IO.userError s!"{label}: P1 result differs from the prediction")

def main (args : List String) : IO UInt32 := do
  let [argument] := args | throw (IO.userError "expected exactly one source cap")
  let some cap := argument.toNat? | throw (IO.userError "invalid source cap")
  unless cap == 2000000 || cap == 20000000 do
    throw (IO.userError "source cap is outside the preregistered pair")
  inspect "positive" good true
  inspect "negative" bad false
  unless (extractTerm [] bad).isNone && (extract [] bad).isNone do
    throw (IO.userError "negative control returned P2 material")
  IO.println "negative extractTerm=none extract=none"
  let some subject := extractTerm [] good | throw (IO.userError "missing positive term")
  unless infer [] subject == some good do
    throw (IO.userError "inferred type does not match the request")
  let input := encodeInput [] subject
  IO.println s!"positive extractTerm={term subject} input_bits={input.length} input={frame input}"
  let checker ← observe checkingTarget input "K2" cap
  let normalizer ← observe normalizingTarget input "L2" cap
  let (some (checkFuel, checked), some (evalFuel, normalBits)) := (checker, normalizer)
    | IO.println "stop=source_cap_reached extractEvidence=not_started"
      return 3
  unless checked == encodeResult (.accepted good) do
    throw (IO.userError "complete type frame differs")
  let some ([], normal) := decodeInput normalBits
    | throw (IO.userError "complete normal frame did not decode to the empty context")
  unless (TypedSK.Normalization.step? normal).isNone &&
      infer [] normal == some good do
    throw (IO.userError "decoded term is not a normal form of the claimed type")
  let some (same, e) := extract [] good | throw (IO.userError "missing P2 evidence")
  unless encodeInput [] same == input && encodeInput [] e.normal == normalBits &&
      e.checkingFuel == checkFuel && e.evaluationFuel == evalFuel do
    throw (IO.userError "P2 evidence differs from the independently observed budgets or frames")
  let .ok () := accept [] same good e
    | throw (IO.userError "original L3 rejected the extracted evidence")
  let .error (.checkRun .fuel) :=
      accept [] same good {e with checkingFuel := checkFuel - 1}
    | throw (IO.userError "L3 did not report checker exhaustion")
  let .error (.evaluationRun .fuel) :=
      accept [] same good {e with evaluationFuel := evalFuel - 1}
    | throw (IO.userError "L3 did not report normalizer exhaustion")
  IO.println s!"positive extract.check={e.checkingFuel} extract.eval={e.evaluationFuel} normal_Gamma=[] normal={term e.normal}"
  IO.println "positive accept=ok check_minus_one=checkRun.fuel eval_minus_one=evaluationRun.fuel"
  return 0
