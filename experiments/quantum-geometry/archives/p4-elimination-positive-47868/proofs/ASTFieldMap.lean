import ASTFieldTrace
import ASTFieldFinish

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open TypedSK (Ty)
open TypeFieldAST (ast success)
open TypeFieldSequence (pack)
open TypedSKValueCodec (bitCode)
open P4Radix.Checker.Wide (evaln_comp_frame)
open Roadmap45.IndexedWindow.Bounded (big)
open P4PreparedEliminationRoot (A C)
local notation "rootB" => P4PreparedEliminationRoot.B
local notation "ceiling" => GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd lit comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private D5.S0.Rewriting.P4OrderedASTTable.env D5.S0.Rewriting.P4OrderedASTTable.scan
  from OrderedASTTable
open private finishDigit fieldCode bitsOf rawTriple astTriple decodeFields assembleFields
  tailGuard aField bField cField orderedFields assembled_exact from OrderedASTTable
open private Scalar.correct from D5.S0.Rewriting.TypedSKRunCode
open private fieldIngress from ASTFieldCapacity
open private finish from TypeFieldAST
open private acceptedInput from ASTFieldFinish
open private evaln_comp_at evaln_pair_at left_at right_at from GuardBounds
open private flagGate from ScanIngressCapacity
open private branch from AtomSingleTest

private theorem finishDigitFrom {env' : Nat} (t : Ty)
    (input : B 1024 (acceptedInput t)) (out : B 512 (success t))
    (fits : Nat.pair env' (finalTag t) < ceiling) :
    (Scalar.code finishDigit).evaln ceiling (Nat.pair env' (finalTag t)) = some (success t) := by
  have right : Code.right.evaln ceiling (Nat.pair env' (finalTag t)) = some (finalTag t) :=
    right_at _ _ fits
  have inside : finalTag t < ceiling := (Nat.right_le_pair _ _).trans_lt fits
  have repack : Hit ceiling (pair fst (pair (lit 0) snd)) (finalTag t) :=
    both (f inside) (both (constHit inside (n:=0) (by decide +kernel)) (s inside))
  have flat : Scalar.value (pair fst (pair (lit 0) snd)) (finalTag t) = acceptedInput t := by
    simp only [pair, fst, snd, lit, finalTag, Nat.unpair_pair, acceptedInput]
  exact evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ right (repack.trans (congrArg some flat)))
    (finishAccepted t input out).1

theorem fieldAtCap (t : Ty) (onFixture : t = A ∨ t = rootB ∨ t = C) :
    (Scalar.code fieldCode).evaln ceiling (bitCode (bitsOf t)) = some (success t) := by
  have w : (bitsOf t).length ≤ 20 := by rcases onFixture with rfl|rfl|rfl <;> decide +kernel
  have fit : B 1024 (acceptedInput t) := by
    rcases onFixture with rfl|rfl|rfl <;> unfold B <;> decide +kernel
  have out : B 512 (success t) := by
    rcases onFixture with rfl|rfl|rfl <;> unfold B <;> decide +kernel
  have endFits : Nat.pair (D5.S0.Rewriting.P4OrderedASTTable.env (bitsOf t)) (finalTag t) < ceiling := by
    rcases onFixture with rfl|rfl|rfl <;> decide +kernel
  rw [fieldIngress (bitsOf t) w, fieldScan t onFixture, Option.bind_some]
  exact finishDigitFrom t fit out endFits

private theorem decodeAt :
    decodeFields.evaln ceiling rawTriple = some astTriple := by
  let a := bitCode (bitsOf A)
  let b := bitCode (bitsOf rootB)
  let c := bitCode (bitsOf C)
  let decoder := Scalar.code fieldCode
  let inner := Nat.pair a 0
  let outer := Nat.pair b inner
  have rBound : rawTriple < ceiling := by decide +kernel
  have oBound : outer < ceiling := by decide +kernel
  have iBound : inner < ceiling := by decide +kernel
  have ca := evaln_comp_at _ _ _ _ _ (left_at c outer rBound) (fieldAtCap C (Or.inr (Or.inr rfl)))
  have ba := evaln_comp_at _ _ _ _ _ (left_at b inner oBound) (fieldAtCap rootB (Or.inr (Or.inl rfl)))
  have aa := evaln_comp_at _ _ _ _ _ (left_at a 0 iBound) (fieldAtCap A (Or.inl rfl))
  have tail := evaln_pair_at _ _ _ _ _ aa (right_at a 0 iBound)
  have afterB := evaln_comp_at _ _ _ _ _ (right_at b inner oBound) tail
  have observedB := evaln_pair_at _ _ _ _ _ ba afterB
  exact evaln_pair_at _ _ _ _ _ ca (evaln_comp_at _ _ _ _ _ (right_at c outer rBound) observedB)

private theorem assembleAt :
    (Scalar.code assembleFields).evaln ceiling astTriple = some (pack [A,rootB,C]) := by
  let x := astTriple
  let prep := fun (value tail : Scalar) => pair (lit 1) (pair (comp snd value) tail)
  let values := prep aField (prep bField (prep cField (lit 0)))
  let live := fun (field body : Scalar) => branch (comp fst field) (lit 0) body
  have room : B 768 x := by unfold B; decide +kernel
  have full := big enoughCap (grow room (by decide))
  have cHit : Hit ceiling cField x := f full
  have bHit : Hit ceiling bField x := left (s full) (subR full)
  have aHit : Hit ceiling aField x := left (right (s full) (subR full)) (subR (subR full))
  have tail : Hit ceiling tailGuard x := right (right (s full) (subR full)) (subR (subR full))
  have prepend {f next : Scalar} (h : Hit ceiling f x) (fit : Scalar.value f x < ceiling)
      (n : Hit ceiling next x) : Hit ceiling (prep f next) x :=
    both (constHit full (by decide +kernel)) (both (right h fit) n)
  have all : Hit ceiling values x := prepend aHit (by decide +kernel)
    (prepend bHit (by decide +kernel) (prepend cHit (by decide +kernel) (constHit full (by decide +kernel))))
  have gate {f body : Scalar} (h : Hit ceiling f x) (fit : Scalar.value f x < ceiling)
      (test : Scalar.value (comp fst f) x = 1) (inner : Hit ceiling body x) :
      Hit ceiling (live f body) x :=
    flagGate room le_rfl (left h fit) test (by simpa only [one_ne_zero, ite_false] using inner)
  have aStage := gate aHit (by decide +kernel) (by decide +kernel) all
  have bStage := gate bHit (by decide +kernel) (by decide +kernel) aStage
  have cStage := gate cHit (by decide +kernel) (by decide +kernel) bStage
  have ready : Hit ceiling assembleFields x :=
    flagGate room (b:=0) (by decide) tail (by decide +kernel) (by simpa using cStage)
  have result : Scalar.value assembleFields x = pack [A,rootB,C] :=
    Part.some_inj.mp ((Scalar.correct assembleFields x).symm.trans assembled_exact)
  exact ready.trans (congrArg some result)

theorem orderedAtCap :
    orderedFields.evaln ceiling Roadmap45.PositiveFrontCapacity.orderedStack = some (pack [A,rootB,C]) :=
  evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ popped decodeAt) assembleAt

#print axioms fieldAtCap
#print axioms orderedAtCap
end Roadmap45.ASTTableCapacity
