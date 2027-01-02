import CycleWireExact

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawFrames65

open Nat.Partrec (Code)
open P4Radix.ImportWord (convert)
open P4WideDigits (readAt)
open P4StreamWindow (writeBit)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair dispatch
  dispatch_value comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode
open private literal literal_value from StreamJoin

-- Parser state = (phase,(current delimiter field buffer,closed field stack)).
private def phase : Scalar := comp fst snd
private def buffer : Scalar := comp fst (comp snd snd)
private def closed : Scalar := comp snd (comp snd snd)
private def length : Scalar := comp fst (comp snd buffer)
private def closedNext : Scalar := comp inc (pair (comp snd buffer) closed)
private def fields : Scalar := comp snd snd

private def needsPayload : Scalar := pair (lit 2) (comp snd snd)
private def close : Scalar := pair (lit 1) (pair (lit 0) closedNext)
private def delimiter : Scalar := dispatch fst close needsPayload
private def append : Scalar := pair (lit 1) (pair (comp writeBit (pair fst buffer)) closed)
private def payload : Scalar :=
  dispatch (comp lessFlag (pair length (lit 16))) (lit 0) append

private def action : Scalar := dispatch phase (lit 0)
  (dispatch (comp equalFlag (pair phase (lit 1))) payload delimiter)

-- Scanner input = ((declared width,64-bit data block),parser state).
private def numeralBit (i : Nat) : Scalar :=
  if i < 64 then comp (readAt 6 i) (comp snd fst) else lit 0

private def visit (i : Nat) : Scalar :=
  let inside := comp lessFlag (pair (lit i) (comp fst fst))
  let checkPadding := dispatch (numeralBit i) snd (lit 0)
  pair fst (dispatch inside checkPadding (comp action (pair (numeralBit i) snd)))

private def scan (i : Nat) : Nat → Scalar
  | 0 => arg
  | n+1 => comp (scan (i+1) n) (visit i)

private def finish : Scalar :=
  dispatch (comp equalFlag (pair (comp phase arg) (lit 1))) (lit 0)
    (dispatch length closed (lit 0))

private def boot : Scalar :=
  pair (pair fst (comp (convert 6) snd)) (lit (Nat.pair 1 0))

private def checked : Scalar :=
  dispatch (comp lessFlag (pair fst (lit 66))) (lit 0)
    (dispatch (comp lessFlag (pair snd (literal 8 (2^64)))) (lit 0)
      (comp finish (comp (scan 0 65) boot)))

/-- Parse the original delimiter frames. Allows 65 declared positions up to
64 significant bits, and up to 16 value bits in each field. -/
def frameReader : Code := Scalar.code checked

/-- The original type-field parser consumes the same result and the same
declared width, with no resynthesis of the request. -/
def typeReader : Code := .comp TypeFieldSequenceShell.fields (.pair frameReader .left)

end D5.S0.Rewriting.P4RawFrames65
