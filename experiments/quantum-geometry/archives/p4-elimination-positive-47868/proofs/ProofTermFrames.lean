import ReplayWire
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4ProofTermFrames

open Nat.Partrec (Code)
open Lax51Proofs.RamToTM (bitsValue)
open TypedSK (Ty Term)
open TypedSKCodec (Bits Token putTokens putToken termTokens tyTokens)
open TypedSKValueCodec (bitCode)
open private concat_value from ReplayWire
open private packets_append unary_bits from TypeFieldAST
open private multiply powerOfTwo power_value from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit comp pair add add_value
    inc arg repeatStep comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

private def sizeA : Scalar := comp fst fst
private def sizeB : Scalar := comp fst snd
private def dataA : Scalar := comp snd fst
private def dataB : Scalar := comp snd snd
private def cat : Scalar :=
  pair (add sizeA sizeB) (add (comp multiply (pair dataB (comp powerOfTwo sizeA))) dataA)

private theorem cat_exact (a b : Bits) :
    Scalar.value cat (Nat.pair (bitCode a) (bitCode b)) = bitCode (a ++ b) := by
  simp [cat, add_value, sizeA, sizeB, dataA, dataB, comp, fst, snd, pair, bitCode,
    power_value, multiply, concat_value, Nat.mul_comm, Nat.add_comm]

private def appendToken (t : Token) : Scalar :=
  comp cat (pair arg (lit (bitCode (putTokens [t]))))

private theorem append_exact (ts : List Token) (t : Token) :
    Scalar.value (appendToken t) (bitCode (putTokens ts)) = bitCode (putTokens (ts ++ [t])) := by
  simp only [appendToken, comp, pair, arg, id_eq, lit, cat_exact, packets_append]

/-- These constructors consume closed numerical representations of the
actual annotated token payloads. Source and emitted syntax are unchanged. -/
def application : Code := Scalar.code (comp (appendToken .app) cat)

def constantK : Code := Scalar.code (comp (appendToken .k) cat)

def constantS : Code := Scalar.code
  (comp (appendToken .s) (comp cat (pair (comp cat fst) snd)))

theorem app_frame (f x : Term) :
    application.eval (Nat.pair (bitCode (putTokens (termTokens f))) (bitCode (putTokens (termTokens x)))) =
      Part.some (bitCode (putTokens (termTokens (.app f x)))) := by
  rw [application, Scalar.correct]
  simp only [comp, cat_exact, ← packets_append, append_exact, termTokens]

theorem k_frame (a b : Ty) :
    constantK.eval (Nat.pair (bitCode (putTokens (tyTokens a))) (bitCode (putTokens (tyTokens b)))) =
      Part.some (bitCode (putTokens (termTokens (.k a b)))) := by
  rw [constantK, Scalar.correct]
  simp only [comp, cat_exact, ← packets_append, append_exact, termTokens]

theorem s_frame (a b c : Ty) :
    constantS.eval (Nat.pair (Nat.pair (bitCode (putTokens (tyTokens a))) (bitCode (putTokens (tyTokens b))))
      (bitCode (putTokens (tyTokens c)))) =
      Part.some (bitCode (putTokens (termTokens (.s a b c)))) := by
  rw [constantS, Scalar.correct]
  simp only [comp, pair, fst, snd, Nat.unpair_pair, cat_exact, ← packets_append, append_exact,
    termTokens, List.append_assoc]

-- For i, emit 010, i ones, then zero.
private def pushOne : Scalar := pair (comp inc fst) (add snd (comp powerOfTwo fst))
private def base : Nat := bitCode [false,true,false]
private def varFrame : Scalar :=
  comp (pair (comp inc fst) snd) (comp (repeatStep pushOne) (pair (lit base) arg))

private theorem adds_one (bits : Bits) :
    Scalar.value pushOne (bitCode bits) = bitCode (bits ++ [true]) := by
  simp [pushOne, pair, comp, inc, fst, snd, add_value, power_value, bitCode, concat_value,
    bitsValue, Nat.bit]

private theorem variable_payload (n : Nat) :
    ((Scalar.value pushOne)^[n]) base = bitCode ([false,true,false] ++ List.replicate n true) := by
  induction n with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply', ih, adds_one, List.append_assoc, ← List.replicate_succ']

def variableFrame : Code := Scalar.code varFrame

theorem var_frame (i : Nat) :
    variableFrame.eval i = Part.some (bitCode (putTokens (termTokens (.var i)))) := by
  rw [variableFrame, Scalar.correct]
  simp only [varFrame, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair, variable_payload,
    inc, fst, snd, bitCode]
  have value : putTokens (termTokens (.var i)) = [false,true,false] ++ List.replicate i true ++ [false] := by
    simp only [termTokens, putTokens, putToken, unary_bits, List.cons_append, List.nil_append]
  rw [value]
  simp [concat_value, bitsValue, Nat.bit]

#print axioms var_frame
#print axioms k_frame
#print axioms s_frame
#print axioms app_frame
end D5.S0.Rewriting.P4ProofTermFrames
