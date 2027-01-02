import ShortRequests
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.IdentityCertificate

open D5.S0.Computability
open D5.S0.Rewriting
open WordNetwork (encodeConfig encodeTape initial_encode run_encode decode_encode_tape)
open TypedSKCodec (Bits)
open TypedSKProofAcceptance (ReadError Target readRun)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open ClosedAtomBoundary (controlRequest)
open R5.ShortIdentity (inputWord typeFrame normalFrame)
open private readOutcome from D5.S0.Rewriting.TypedSKProofAcceptance

open private compact from D5.S0.Rewriting.TypedSKCheckNetwork in
abbrev checker : Complexity.Machine := compact


abbrev normalizer : Complexity.Machine := TypedSKSharedLoop.compact

def checkStart (w : Bits) : Complexity.Config checker := Complexity.initial checker w

def evalStart (w : Bits) : Complexity.Config normalizer :=
  ⟨normalizer.start, Complexity.StackEncoding.homeTape (show Complexity.StackMachine.Registers 4 from fun i => if i = 0 then w else [])⟩

def readSource (v : Option (Bool × Complexity.Tape)) : Except ReadError (Bool × Bits) :=
  match v with
  | none => .error .fuel
  | some (b,t) => .ok (b,t.output)

private theorem code_read (v : Option (Bool × Complexity.Tape)) :
    readOutcome (v.map (fun (decision, t) => Sum.inr (decision, encodeTape t))) =
      readSource v := by
  cases v with
  | none => rfl
  | some answer =>
    obtain ⟨d,t⟩ := answer
    simp only [readOutcome, Option.map_some, readSource, decode_encode_tape]

theorem check_read_eq (fuel : Nat) (w : Bits) :
    readRun checkingTarget fuel w = readSource (Complexity.run checker fuel (checkStart w)) := by
  change readOutcome (WordNetwork.run (WordNetwork.compile checker _) fuel
    (WordNetwork.initial (WordNetwork.compile checker _) w)) = _
  rw [initial_encode, run_encode, code_read]
  rfl

theorem eval_read_eq (fuel : Nat) (w : Bits) :
    readRun normalizingTarget fuel w = readSource (Complexity.run normalizer fuel (evalStart w)) := by
  have fit : normalizer.states + 1 ≤ 4096 := by decide
  change readOutcome (WordNetwork.run (WordNetwork.compile normalizer fit) fuel
    (encodeConfig normalizer fit (evalStart w))) = _
  rw [run_encode, code_read]

theorem direct_check_4096 :
    (Complexity.run checker 4096 (checkStart (inputWord controlRequest))).isNone = true := by
  decide +kernel

theorem direct_eval_4096 :
    (Complexity.run normalizer 4096 (evalStart (inputWord controlRequest))).isNone = true := by
  decide +kernel

#print axioms check_read_eq
#print axioms eval_read_eq
#print axioms direct_check_4096
#print axioms direct_eval_4096

end Roadmap45.IdentityCertificate
