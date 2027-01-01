import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
import D5.S0.Computability.WordNetwork.BiTagIndexedRuns

set_option autoImplicit false

namespace N3Index
open D5.S0.Computability.WordNetwork
open BiTagIndexedRuns (Blocks Cursor IndexedConfig)
open BiTagUniversalReduction (translate sourceLetters sourceControl sourceNativeStates)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open D5.S0.Rewriting.TypedSK (Ty Term identity)
open Nat.Partrec (Code)
open Turing PartrecToTM2

def identityRequest : Request :=
  let a := Ty.atom 0
  let t := identity a
  ⟨[], t, .arr a a, ⟨222529,155971,t⟩⟩

private def window (n : Nat) : Config :=
  ⟨⟨biTagReference.start.val, Nat.lt_of_lt_of_le biTagReference.start.isLt (by decide)⟩,
    ⟨(BiTagIndexedRuns.rulePrefix sourceLetters).take n, List.replicate n 1⟩⟩

def six : Program 6 := compile biTagReference (by decide)
end N3Index

namespace N3Index
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (pack)

private def readCells (text : String) : IO (List Word) :=
  text.toList.mapM fun ch => do
    let n := ch.toNat - '0'.toNat
    if h : '0'.toNat ≤ ch.toNat ∧ n < 4 then
      pure (⟨n, Nat.lt_trans h.2 (by decide)⟩ : Word)
    else
      throw (IO.userError "bad cell in previously accepted split")

private def readBoundary (line : String) : IO Config := do
  let ["512", "4", "0", l, r] := (line.dropEndWhile (· == '\n')).toString.splitOn "\t"
    | throw (IO.userError "bad previously accepted boundary header")
  let left ← readCells l
  let right ← readCells r
  unless left.length == 517 && right.length == 509 && right.headD 0 == 2 do
    throw (IO.userError "bad previously accepted split lengths or scan")
  pure ⟨0, ⟨left, right⟩⟩

private def render (i : Nat) (c : Config) : String :=
  let digits (l : List Word) := String.ofList (l.map (fun w => Char.ofNat (48 + w.val)))
  let offset : Int := 513 - (c.tape.right.length : Int)
  s!"{i}\t{offset}\t{c.state.val}\t{digits c.tape.left}\t{digits c.tape.right}\n"

private def writeWindow (file : IO.FS.Handle) (i : Nat) (c : Config) : Nat → IO Config
  | 0 => do
    file.putStr (render i c)
    pure c
  | n + 1 => do
    if c.tape.left.isEmpty || c.tape.right.isEmpty then
      throw (IO.userError "touched an unproved suffix")
    file.putStr (render i c)
    match D5.S0.Computability.WordNetwork.tick six c with
    | .next d => writeWindow file (i + 1) d n
    | _ => throw (IO.userError "halt or fault before the 8192 cutoff")

def exportMain (args : List String) : IO Unit := do
  let [originalRequest, initialPath, splitPath, out] := args
    | throw (IO.userError "usage: request-value first-boundary split output")
  let word ← IO.FS.readFile originalRequest
  let x := pack identityRequest
  unless word.trimAscii.toString == toString x && x.size == 953 &&
      identityRequest.evidence.checkingFuel == 222529 &&
      identityRequest.evidence.evaluationFuel == 155971 do
    throw (IO.userError "original N3 request mismatch")
  let first ← IO.FS.readFile initialPath
  unless first == render 0 (window 513) do
    throw (IO.userError "original initial window mismatch")
  let split ← IO.FS.readFile splitPath
  let start ← readBoundary split
  let file ← IO.FS.Handle.mk out .write
  let final ← writeWindow file 512 start (8192 - 512)
  file.flush
  IO.println s!"identity_pack_width={x.size} checking={identityRequest.evidence.checkingFuel} evaluation={identityRequest.evidence.evaluationFuel} initial_q={(window 513).state.val} start_tick=512 end_tick=8192"
  IO.println s!"endpoint_state={final.state.val} endpoint_scan={final.tape.scan.val} endpoint_left={final.tape.left.length} endpoint_right={final.tape.right.length}"

end N3Index

def main (args : List String) : IO Unit := N3Index.exportMain args
