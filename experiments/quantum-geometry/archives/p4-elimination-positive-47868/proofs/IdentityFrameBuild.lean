import GuardedRawIntroduction
import ProofTermFrames

set_option autoImplicit false
namespace D5.S0.Rewriting.IdentityFrameBuild

open Nat.Partrec (Code)
open TypedSK (Ty Term identity)
open TypedSKCodec (Bits Token putTokens tyTokens termTokens contextTokens encodeInput)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open private concat_value from ReplayWire
open private packets_append unary_bits from TypeFieldAST
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit pair comp fst snd add
  add_value inc repeatStep dispatch dispatch_value comp_eval from D5.S0.Rewriting.TypedSKRunCode

private def double : Scalar := add arg arg

private def shift : Scalar := comp (repeatStep double) (pair fst snd)

private theorem shift_value (n k : Nat) :
    Scalar.value shift (Nat.pair n k) = n * 2^k := by
  simp only [shift, comp, pair, fst, snd, Nat.unpair_pair, repeatStep]
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Function.iterate_succ_apply', ih, double, add_value, Nat.pow_succ]
    simp only [arg, id_eq, Nat.mul_two, Nat.mul_add]

private def concat : Scalar :=
  pair (add (comp fst fst) (comp fst snd))
    (add (comp snd fst) (comp shift (pair (comp snd snd) (comp fst fst))))

private theorem concat_exact (a b : Bits) :
    Scalar.value concat (Nat.pair (bitCode a) (bitCode b)) = bitCode (a ++ b) := by
  simp [concat, comp, pair, fst, snd, add_value, bitCode, shift_value, concat_value, Nat.mul_comm]

private abbrev Piece := Option Token

private def fragments (a : Ty) : Piece → Bits
  | none => putTokens (tyTokens a)
  | some tok => putTokens [tok]

private def template : List Piece :=
  [some .emptyContext, none, none, none, some .arrow, none, some .s,
   none, none, none, some .arrow, some .k, some .app, none, none, some .k, some .app]

private def appendPiece (current : Scalar) (piece : Piece) : Scalar :=
  comp concat (pair current (piece.elim arg fun tok => lit (bitCode (putTokens [tok]))))

private theorem append_value (a : Ty) (cur : Scalar) (step : Piece) (old : Bits)
    (base : Scalar.value cur (bitCode (putTokens (tyTokens a))) = bitCode old) :
    Scalar.value (appendPiece cur step) (bitCode (putTokens (tyTokens a))) =
      bitCode (old ++ fragments a step) := by
  cases step <;> simp [appendPiece, comp, pair, base, arg, lit, fragments, concat_exact]

private theorem collect (a : Ty) (pieces : List Piece) (cur : Scalar) (old : Bits)
    (base : Scalar.value cur (bitCode (putTokens (tyTokens a))) = bitCode old) :
    Scalar.value (pieces.foldl appendPiece cur) (bitCode (putTokens (tyTokens a))) =
      bitCode (old ++ (pieces.map (fragments a)).flatten) := by
  induction pieces generalizing cur old with
  | nil => simpa using base
  | cons piece tail ih =>
    simp only [List.foldl_cons, List.map_cons, List.flatten_cons]
    rw [ih _ _ (append_value a cur piece old base), List.append_assoc]

private def assembly : Scalar := template.foldl appendPiece (lit (bitCode []))

theorem assemble_exact (a : Ty) :
    Scalar.value assembly (bitCode (putTokens (tyTokens a))) =
      bitCode (encodeInput [] (identity a)) := by
  rw [assembly, collect a template _ [] (by rfl), List.nil_append]
  simp only [template, fragments, encodeInput, contextTokens, identity, termTokens, tyTokens,
    List.map_cons, List.map_nil, List.flatten_cons, List.flatten_nil, packets_append,
    List.append_assoc, List.append_nil]

private def pushOne : Scalar := pair (comp inc fst) (add snd (comp shift (pair (lit 1) fst)))
private def atomBits : Scalar :=
  comp (pair (comp inc fst) snd) (comp (repeatStep pushOne) (pair (lit (bitCode [false,false,false])) arg))

private theorem push_value (xs : Bits) :
    Scalar.value pushOne (bitCode xs) = bitCode (xs ++ [true]) := by
  simp [pushOne, comp, pair, inc, fst, snd, add_value, bitCode, shift_value, concat_value,
    bitsValue, Nat.bit, lit]

private theorem atom_repeat (n : Nat) :
    ((Scalar.value pushOne)^[n]) (bitCode [false,false,false]) =
      bitCode ([false,false,false] ++ List.replicate n true) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, push_value, List.append_assoc, ← List.replicate_succ']

private theorem atom_exact (n : Nat) :
    Scalar.value atomBits n = bitCode (putTokens (tyTokens (.atom n))) := by
  simp only [atomBits, comp, pair, repeatStep, lit, arg, id_eq, Nat.unpair_pair, atom_repeat,
    inc, fst, snd]
  have tokens : putTokens (tyTokens (.atom n)) =
      [false,false,false] ++ List.replicate n true ++ [false] := by
    simp only [tyTokens, putTokens, TypedSKCodec.putToken, unary_bits, List.cons_append, List.nil_append]
  rw [tokens]
  generalize [false,false,false] ++ List.replicate n true = xs
  simp [bitCode, concat_value, bitsValue, Nat.bit]

def closedAtomFrame : Code := Scalar.code (comp assembly atomBits)

theorem closed_atom_frame (n : Nat) :
    closedAtomFrame.eval n = Part.some (bitCode (encodeInput [] (identity (.atom n)))) := by
  rw [closedAtomFrame, Scalar.correct]
  simp only [comp, atom_exact, assemble_exact]

#print axioms closed_atom_frame
end D5.S0.Rewriting.IdentityFrameBuild
