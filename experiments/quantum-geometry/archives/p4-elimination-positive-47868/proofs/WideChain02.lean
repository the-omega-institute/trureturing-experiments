import WideMove03
set_option autoImplicit false

namespace D5.S0.Rewriting.P4Radix.Checker.Wide
open D5.S0.Computability.WordNetwork
open TypedSKExecutableAcceptance (checkingTarget)
open TypedSKValueCodec (packInput)
open Nat.Partrec (Code)
open private Scalar.code Scalar.value from D5.S0.Rewriting.TypedSKRunCode
open private command from ShortTick
open private front apply operation inputFrame instruction from WideMove03

def start : Code := .comp widenCode (.comp .left Joint.startWithFuel)

private def loopCode (tickCode : Code) : Nat → Code
  | 0 => Code.id
  | n+1 => .comp tickCode (loopCode tickCode n)

def originalPrefix (n : Nat) : Code := .comp (loopCode (step p 7) n) start

private def say (s : String) : IO Unit := do
  IO.println s
  (← IO.getStdout).flush

private def differences (arg : Nat) : IO Unit := do
  let cmd := (Scalar.code (command p 7)).evaln budget arg
  let packed := (Scalar.code (front p 7)).evaln budget arg
  let result := packed.bind ((Scalar.code (apply 7)).evaln budget)
  say s!"stages command={cmd} inputBits={arg.size} packedBits={(packed.map Nat.size)} applyBits={(result.map Nat.size)}"
  if let some x := packed then
    let op := (Scalar.value instruction x).unpair.2
    let body := (Scalar.code (operation 7 op)).evaln budget x
    say s!"stages op={op} directSelectedBits={body.map Nat.size}"

def oneByOne : IO Unit := do
  let fuel := 222529
  let maxTicks := 160
  let original := packInput (closed, fuel)
  let first := checkingTarget.initial closed
  let begin ← IO.monoNanosNow
  let n := Code.right.evaln budget original
  let got := start.evaln budget original
  say s!"input={original} passedFuel={n} sampledTicks={maxTicks} budgetBits=4097 start={got == some (Six.start 7 first)}"
  unless n == some fuel && got == some (Six.start 7 first) do
    throw (IO.userError "fixed object did not load the original request")
  let mut x := got.getD 0
  let mut c := first
  let stepCode := step p 7
  let mut coverage := #[]
  for j in [:maxTicks] do
    let before := c
    let expected := Six.clip 7 (tick p c)
    let want := Six.observe 7 expected
    let actual := stepCode.evaln budget x
    let opcode := (Scalar.value (command p 7) x).unpair.2
    if !coverage.contains opcode then
      coverage := coverage.push opcode
    if actual != some want then
      say s!"FIRST difference at tick={j+1}, q={c.state.val}, scan={c.tape.scan.val}, op={opcode}, L={c.tape.left.length}, R={c.tape.right.length}, wantedBits={want.size}, actualBits={actual.map Nat.size}"
      say s!"input L={c.tape.left.map Fin.val} R={c.tape.right.map Fin.val}"
      differences x
      throw (IO.userError "wide numerical tick differs from the source")
    x := actual.getD 0
    if let some (.next next) := expected then
      c := next
      if [1,2,66,67,68,80,96,128,160].contains (j+1) then
        let t ← IO.monoNanosNow
        say s!"tick={j+1} q={c.state.val} op={opcode} before={before.state.val} L={c.tape.left.length} R={c.tape.right.length} bits={x.size} ns={t-begin} exact=true"
        if [68,160].contains (j+1) then
          say s!"  complete L={c.tape.left.map Fin.val} R={c.tape.right.map Fin.val}"
    else
      say s!"first matched terminal or window endpoint tick={j+1}, op={opcode}, code={x}, coverage={coverage}"
      return
  say s!"verified all {maxTicks} chained ticks; source opcodes={coverage}"

#eval oneByOne
end D5.S0.Rewriting.P4Radix.Checker.Wide
